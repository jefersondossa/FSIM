//------------------------------------------------------------------------------
// L-shaped plate: convergence study of the global-local enriched FEM (MEFG-GL)
//------------------------------------------------------------------------------
// For each pair of refinement levels (global, local) and each formulation
//   - elast : displacement formulation (Elasticity2D + GlobalLocalEnrichment)
//   - mixed : u-p formulation          (MixedElasticity + MixedGlobalLocalEnrichment)
// the program
//   1. generates the global and local meshes with gmsh (examples/ChapaL/*.geo);
//   2. solves the global problem;
//   3. solves the local problem (Dirichlet data interpolated from the global one);
//   4. builds the enriched global model, selecting automatically the enriched
//      connects outside the buffer zone (MEFGGlobalLocalTools::SelectEnrichedConnectsBuffer,
//      as in BubbleConvergence.cpp) or around the corner (SelectEnrichedConnects, layers);
//   5. repeats 3-4 for the requested number of global-local iterations;
//   6. computes the errors of the global, local and enriched solutions with respect
//      to the exact (Williams, mode I) solution of the re-entrant corner, and the
//      strain energy U = 1/2 sol.rhs of the global and enriched models with its
//      relative error |U - Uref|/Uref.
// At the end it prints convergence tables and writes them to CSV files.
//
// Only the displacement field is enriched, also in the mixed formulation.
//
// Usage (all arguments optional, key=value):
//   ./chapaLConv form=both eG=2,4,8 eL=8,16,32 order=2 nu=0.3 iterations=2
//                buffer=0 pOrder=1 pDisc=1 Uref=<value> out=ChapaL_results vtk=0
//   form       elast | mixed | both
//   eG, eL     elements per line (each line has length 0.5, h = 0.5/n) of the
//              global and local meshes. Lists are paired run by run; a list with a
//              single value is repeated for every run. eL must be a multiple of eG
//              (nested meshes, required by the local-to-global correspondence).
//   order      geometric (and displacement) order of the elements (2: Q9)
//   E, nu      material data (plane strain)
//   iterations number of global-local iterations
//   buffer     thickness of the buffer zone: the part of the overlapping region
//              closer than `buffer` to the boundary between the local and the global
//              models (the local Dirichlet boundary, material 2 of chapaLLocal.geo),
//              where no global connect is enriched. The enrichment stays in the
//              region around the corner; the notch faces are not part of that
//              boundary. The enrichment is defined by global elements, so the buffer
//              obtained is rounded up to whole global elements (reported as
//              "effective buffer"). 0 (default): enrich every connect of the
//              overlapping region not shared with the rest of the global mesh.
//   layers     alternative (topological) selection, used instead of the buffer when
//              > 0: number of element layers around the corner (1 reproduces the
//              hand-picked connects of mefgGlobalLocal.cpp). Default 0 (buffer).
//   pOrder     order of the pressure space of the mixed formulation (hierarchical
//              shape functions; 0 = constant per element)
//   pDisc      1: discontinuous pressure (independent DOFs per element),
//              0: continuous pressure (e.g. order=2 pOrder=1 pDisc=0: Taylor-Hood)
//   Uref       reference strain energy. Default: exact value of the Williams
//              solution, U = 1/2 int_{Gamma_N} t.u ds (Clapeyron; the notch faces
//              are traction free and the supports do no work)
//   out        output folder (meshes, csv and vtu files)
//   vtk        1 to write .vtu files of every model (last iteration)
//
// Strain energy: computed as in mef.cpp / mefgGlobalLocal.cpp, U = 1/2 sol.rhs,
// for the global and enriched models (homogeneous Dirichlet data, so the penalty
// does no work). It is not computed for the local model: its Dirichlet data are
// not homogeneous (the penalty terms dominate sol.rhs) and it covers only part of
// the domain. Since U - U_h = 1/2 ||u - u_h||_E^2 for the displacement
// formulation, eU converges with twice the rate of the energy norm.
//------------------------------------------------------------------------------

#include "GeoMesh.h"
#include "LinearAnalysis.h"
#include "MixedCompMesh.h"
#include "GmshTools.h"
#include "VTUGenerator.h"
#include "L2Projection.h"
#include "Elasticity2D.h"
#include "MixedElasticity.h"
#include "InterpolatedBC.h"
#include "EigenSpMatrix.h"
#include "ElementEnriched.h"
#include "GlobalLocalEnrichment.h"
#include "MixedGlobalLocalEnrichment.h"
#include "MEFGGlobalLocalTools.h"
#include "GlobalLocalConvergence.h"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#ifndef CHAPAL_GEO_DIR
#define CHAPAL_GEO_DIR "."
#endif

namespace fs = std::filesystem;
using GLConv::ModelResult;
using GLConv::RunResult;

//------------------------------------------------------------------------------
// Problem data
//------------------------------------------------------------------------------
namespace ChapaL {

    const int dimension = 2;

    // Global mesh materials (chapaLGlobal.geo)
    const int matGlobal   = 1;
    const int matOverlap  = 2;   // overlapping region
    const int matFixed    = 3;   // fixed support at D = (0,0)
    const int matVertical = 4;   // vertical support at A
    const int matAB = 5, matBC = 6, matEF = 7, matFA = 8;  // Neumann (exact tractions)

    // Local mesh materials (chapaLLocal.geo)
    const int matLocal     = 1;
    const int matInterface = 2;  // boundary with the global model

    // Williams solution, mode I, 270 degrees corner
    const REAL A = 1.0;
    const REAL Q = 0.543075579;
    const REAL lambda = 0.544483737;

    /// Exact displacement and gradient (plane strain)
    std::function<void (const VecDouble &, VecDouble &, MatrixDouble &)> ExactSolution(REAL young, REAL nu){
        return [young, nu](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
            const REAL x = coord[0];
            const REAL y = coord[1];
            const REAL r = sqrt(x*x + y*y);
            const REAL theta = atan2(y, x);
            const REAL kappa = 3. - 4.*nu;
            const REAL G = young / (2.*(1.+nu));
            const REAL C = A/(2.*G);

            u[0] = C * pow(r, lambda) * ((kappa - Q*(lambda+1))*cos(lambda*theta) - lambda*cos((lambda-2)*theta));
            u[1] = C * pow(r, lambda) * ((kappa + Q*(lambda+1))*sin(lambda*theta) + lambda*sin((lambda-2)*theta));

            const REAL dUxdr = C * lambda * pow(r, lambda-1) * ((kappa - Q*(lambda+1))*cos(lambda*theta) - lambda*cos((lambda-2)*theta));
            const REAL dUydr = C * lambda * pow(r, lambda-1) * ((kappa + Q*(lambda+1))*sin(lambda*theta) + lambda*sin((lambda-2)*theta));
            const REAL dUxdt = C * pow(r, lambda) * (-(kappa - Q*(lambda+1))*lambda*sin(lambda*theta) + lambda*(lambda-2)*sin((lambda-2)*theta));
            const REAL dUydt = C * pow(r, lambda) * ( (kappa + Q*(lambda+1))*lambda*cos(lambda*theta) + lambda*(lambda-2)*cos((lambda-2)*theta));

            gradU(0,0) = dUxdr*(x/r) - dUxdt*(y/(r*r));
            gradU(0,1) = dUxdr*(y/r) + dUxdt*(x/(r*r));
            gradU(1,0) = dUydr*(x/r) - dUydt*(y/(r*r));
            gradU(1,1) = dUydr*(y/r) + dUydt*(x/(r*r));
        };
    }

    /// Exact traction sigma*n on a straight boundary with outward normal (nx, ny).
    /// The stress of the Williams solution does not depend on E and nu.
    std::function<void (const VecDouble &, VecDouble &)> Traction(REAL nx, REAL ny){
        return [nx, ny](const VecDouble &coord, VecDouble &force){
            const REAL x = coord[0];
            const REAL y = coord[1];
            const REAL r = sqrt(x*x + y*y);
            const REAL theta = atan2(y, x);
            const REAL f = A*lambda*pow(r, lambda-1);

            const REAL sxx = f*((2 - Q*(lambda+1))*cos((lambda-1)*theta) - (lambda-1)*cos((lambda-3)*theta));
            const REAL syy = f*((2 + Q*(lambda+1))*cos((lambda-1)*theta) + (lambda-1)*cos((lambda-3)*theta));
            const REAL sxy = f*((lambda-1)*sin((lambda-3)*theta) + Q*(lambda+1)*sin((lambda-1)*theta));

            force[0] = sxx*nx + sxy*ny;
            force[1] = sxy*nx + syy*ny;
        };
    }

    /// Neumann boundaries: material, end points and outward normal
    struct NeumannEdge { int mat; REAL x0, y0, x1, y1, nx, ny; };
    std::vector<NeumannEdge> NeumannEdges(){
        const REAL r = sqrt(2.), b = sqrt(2.)/2., s = sqrt(2.)/2.;
        return {{matAB,  r, 0., 0.,  r,  s,  s},     // A -> B
                {matBC, 0.,  r, -b,  b, -s,  s},     // B -> C
                {matEF, -b, -b, 0., -r, -s, -s},     // E -> F
                {matFA, 0., -r,  r, 0.,  s, -s}};    // F -> A
    }

    /// Exact strain energy U = 1/2 int_{Gamma_N} t.u ds (Clapeyron). The notch faces
    /// are traction free and the supports do no work (u = 0 at D, u_y = 0 at A).
    REAL ExactStrainEnergy(REAL young, REAL nu){
        auto exact = ExactSolution(young, nu);
        VecDouble x(2), u(2), t(2);
        MatrixDouble gradU(2,2);
        std::vector<REAL> pts, wts;
        GLConv::CompositeGauss(0., 1., 200, pts, wts);
        REAL work = 0.;
        for (auto &e : NeumannEdges()){
            auto traction = Traction(e.nx, e.ny);
            const REAL len = sqrt((e.x1-e.x0)*(e.x1-e.x0) + (e.y1-e.y0)*(e.y1-e.y0));
            for (size_t q = 0; q < pts.size(); q++){
                x[0] = e.x0 + pts[q]*(e.x1-e.x0);
                x[1] = e.y0 + pts[q]*(e.y1-e.y0);
                exact(x, u, gradU);
                traction(x, t);
                work += (t[0]*u[0] + t[1]*u[1]) * wts[q] * len;
            }
        }
        return 0.5 * work;
    }
}

//------------------------------------------------------------------------------
// Configuration
//------------------------------------------------------------------------------
struct Config {
    std::vector<std::string> forms = {"elast", "mixed"};
    std::vector<int> eG = {4, 8, 16, 32};
    std::vector<int> eL = {8, 16, 32, 64};
    int order = 2;
    REAL young = 1.;
    REAL nu = 0.3;
    int iterations = 2;
    REAL buffer = 0.25;                 // thickness of the buffer zone (no enrichment)
    int layers = 0;                   // > 0: layers around the corner instead of the buffer
    GLConv::PressureSpace pressure;   // pOrder = 1, pDisc = 1
    REAL Uref = GLConv::NaN();        // NaN: exact value (computed in main)
    std::string out = "ChapaL_results";
    bool vtk = false;
};

void PrintUsage(){
    std::cout << "Usage: chapaLConv [form=elast|mixed|both] [eG=2,4,8] [eL=8,16,32] [order=2]\n"
              << "                  [E=1] [nu=0.3] [iterations=2] [buffer=0] [layers=0] [pOrder=1] [pDisc=1]\n"
              << "                  [Uref=<exact>] [out=ChapaL_results] [vtk=0]\n"
              << "See the header of examples/ChapaLConvergence.cpp for details.\n";
}

bool ParseArguments(int argc, char **argv, Config &cfg){
    for (int i = 1; i < argc; i++){
        std::string arg = argv[i];
        if (arg == "-h" || arg == "--help" || arg == "help"){ PrintUsage(); return false; }
        auto pos = arg.find('=');
        if (pos == std::string::npos){ std::cerr << "Invalid argument: " << arg << "\n"; PrintUsage(); return false; }
        std::string key = arg.substr(0, pos), val = arg.substr(pos+1);
        if      (key == "form"){
            if (val == "both") cfg.forms = {"elast", "mixed"};
            else if (val == "elast" || val == "mixed") cfg.forms = {val};
            else { std::cerr << "form must be elast, mixed or both\n"; return false; }
        }
        else if (key == "eG") cfg.eG = GLConv::ParseIntList(val);
        else if (key == "eL") cfg.eL = GLConv::ParseIntList(val);
        else if (key == "order") cfg.order = std::stoi(val);
        else if (key == "E") cfg.young = std::stod(val);
        else if (key == "nu") cfg.nu = std::stod(val);
        else if (key == "iterations") cfg.iterations = std::stoi(val);
        else if (key == "buffer") cfg.buffer = std::stod(val);
        else if (key == "layers") cfg.layers = std::stoi(val);
        else if (GLConv::ParsePressureOption(key, val, cfg.pressure)) {}
        else if (key == "Uref") cfg.Uref = std::stod(val);
        else if (key == "out") cfg.out = val;
        else if (key == "vtk") cfg.vtk = (std::stoi(val) != 0);
        else { std::cerr << "Unknown option: " << key << "\n"; PrintUsage(); return false; }
    }

    if (!GLConv::PairRefinementLists(cfg.eG, cfg.eL)) return false;
    if (cfg.iterations < 1){ std::cerr << "iterations must be >= 1\n"; return false; }
    if (cfg.buffer < 0.){ std::cerr << "buffer must be >= 0\n"; return false; }
    if (cfg.layers > 0 && cfg.buffer > 0.){
        std::cerr << "Use either buffer (buffer zone) or layers (layers around the corner), not both\n";
        return false;
    }
    if (std::find(cfg.forms.begin(), cfg.forms.end(), "mixed") != cfg.forms.end()){
        if (!GLConv::CheckPressureSpace(cfg.pressure, cfg.order)) return false;
    }
    return true;
}

//------------------------------------------------------------------------------
// Meshes
//------------------------------------------------------------------------------

/// Generates (gmsh) and reads a mesh of the L plate with nEl elements per line
GeoMesh *CreateGeoMesh(const std::string &geoName, int nEl, const Config &cfg){

    fs::path meshDir = fs::path(cfg.out) / "meshes";
    fs::create_directories(meshDir);

    std::string geoFile = (fs::path(CHAPAL_GEO_DIR) / (geoName + ".geo")).string();
    std::string mshFile = (meshDir / (geoName + "_n" + std::to_string(nEl) + "_o" + std::to_string(cfg.order) + ".msh")).string();

    if (!GmshTools::GenerateMesh(geoFile, mshFile, ChapaL::dimension, cfg.order, {{"nEl", nEl}})){
        PanicButton();
    }

    GeoMesh *gmesh = new GeoMesh();
    GmshTools::Read(*gmesh, mshFile);
    return gmesh;
}

//------------------------------------------------------------------------------
// Displacement formulation (Elasticity2D)
//------------------------------------------------------------------------------

/// Boundary conditions of the global displacement mesh
void InsertGlobalBCs(CompMesh *cmesh){
    using namespace ChapaL;
    MatrixDouble val1(2,2); val1.setZero();
    VecDouble val2(2); val2.setZero();
    cmesh->InsertMaterial(new L2Projection(matFixed, dimension-2, BoundaryConditionType::kDirichlet, val1, val2));
    val2[1] = 1.0;
    cmesh->InsertMaterial(new L2Projection(matVertical, dimension-2, BoundaryConditionType::kDirectionalHomogeneousDirichlet, val1, val2));
    val2.setZero();

    for (auto &e : NeumannEdges()){
        L2Projection *proj = new L2Projection(e.mat, dimension-1, BoundaryConditionType::kNeumann, val1, val2);
        proj->SetForcingFunction(Traction(e.nx, e.ny));
        cmesh->InsertMaterial(proj);
    }
}

CompMesh *CreateGlobalElast(GeoMesh *gmesh, const Config &cfg){
    using namespace ChapaL;
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);

    auto exact = ExactSolution(cfg.young, cfg.nu);
    for (int mat : {matGlobal, matOverlap}){
        Elasticity2D *elast = new Elasticity2D(mat, cfg.young, cfg.nu, false, 1.0);
        elast->SetExactSolution(exact);
        cmesh->InsertMaterial(elast);
    }
    InsertGlobalBCs(cmesh);
    cmesh->AutoBuild();
    return cmesh;
}

CompMesh *CreateLocalElast(GeoMesh *gmesh, CompMesh *cmeshG, const Config &cfg,
                           std::map<int,int> &elCorr, std::map<int, MatrixDouble> &nodeCorr){
    using namespace ChapaL;
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);

    Elasticity2D *elast = new Elasticity2D(matLocal, cfg.young, cfg.nu, false, 1.0);
    elast->SetExactSolution(ExactSolution(cfg.young, cfg.nu));
    cmesh->InsertMaterial(elast);

    cmesh->InsertMaterial(new InterpolatedBC(matInterface, dimension-1, 2, BoundaryConditionType::kDirichlet,
                                             &elCorr, &nodeCorr, cmeshG));
    cmesh->AutoBuild();
    return cmesh;
}

//------------------------------------------------------------------------------
// Mixed formulation (MixedElasticity)
//------------------------------------------------------------------------------
MixedCompMesh *CreateGlobalMixed(GeoMesh *gmesh, const Config &cfg){
    using namespace ChapaL;
    std::vector<CompMesh *> meshvector(2);

    // Displacement space (isoparametric)
    meshvector[0] = new CompMesh(gmesh, ApproxType::EIsoparametric);
    meshvector[0]->InsertMaterial(new WeakForm(matGlobal, 2));
    meshvector[0]->InsertMaterial(new WeakForm(matOverlap, 2));
    InsertGlobalBCs(meshvector[0]);
    meshvector[0]->AutoBuild();

    // Pressure space (hierarchical, order and continuity from the configuration)
    meshvector[1] = GLConv::CreatePressureMesh(gmesh, {matGlobal, matOverlap},
                                               {matFixed, matVertical, matAB, matBC, matEF, matFA},
                                               cfg.pressure);

    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    auto exact = ExactSolution(cfg.young, cfg.nu);
    for (int mat : {matGlobal, matOverlap}){
        MixedElasticity *mixed = new MixedElasticity(mat, dimension, cfg.young, cfg.nu);
        mixed->SetExactSolution(exact);
        cmesh->InsertMaterial(mixed);
    }
    cmesh->AutoBuild();
    return cmesh;
}

MixedCompMesh *CreateLocalMixed(GeoMesh *gmesh, CompMesh *cmeshG, const Config &cfg,
                                std::map<int,int> &elCorr, std::map<int, MatrixDouble> &nodeCorr){
    using namespace ChapaL;
    std::vector<CompMesh *> meshvector(2);

    meshvector[0] = new CompMesh(gmesh, ApproxType::EIsoparametric);
    meshvector[0]->InsertMaterial(new WeakForm(matLocal, 2));
    meshvector[0]->InsertMaterial(new InterpolatedBC(matInterface, dimension-1, 2, BoundaryConditionType::kDirichlet,
                                                     &elCorr, &nodeCorr, cmeshG));
    meshvector[0]->AutoBuild();

    meshvector[1] = GLConv::CreatePressureMesh(gmesh, {matLocal}, {matInterface}, cfg.pressure);

    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    MixedElasticity *mixed = new MixedElasticity(matLocal, dimension, cfg.young, cfg.nu);
    mixed->SetExactSolution(ExactSolution(cfg.young, cfg.nu));
    cmesh->InsertMaterial(mixed);
    cmesh->AutoBuild();
    return cmesh;
}

//------------------------------------------------------------------------------
// One run (pair of refinement levels)
//------------------------------------------------------------------------------
RunResult RunCase(const std::string &form, int eG, int eL, const Config &cfg){
    using namespace ChapaL;
    const bool mixed = (form == "mixed");

    RunResult result;
    result.eG = eG;
    result.eL = eL;

    std::cout << "\n=============================================================\n"
              << " " << form << ": global nEl = " << eG << " (h = " << 0.5/eG << "), local nEl = "
              << eL << " (h = " << 0.5/eL << ")\n"
              << "=============================================================\n";

    const std::string tag = form + "_G" + std::to_string(eG) + "_L" + std::to_string(eL);
    auto vtkFile = [&](const std::string &name){ return (fs::path(cfg.out) / name).string(); };

    // Global model
    GeoMesh *gmeshG = CreateGeoMesh("chapaLGlobal", eG, cfg);
    CompMesh *cmeshG = mixed ? static_cast<CompMesh*>(CreateGlobalMixed(gmeshG, cfg))
                             : CreateGlobalElast(gmeshG, cfg);
    result.global = GLConv::SolveAndEvaluate(cmeshG, SolverType::ELDLt, "global"+std::to_string(eG), form,
                          true, cfg.Uref, vtkFile(cfg.vtk ? tag + "_global" : "global"+std::to_string(eG)));

    // Local model and local-to-global correspondence
    std::map<int,int> elCorr;
    std::map<int, MatrixDouble> nodeCorr;
    std::map<int,int> enrichedConnects;

    GeoMesh *gmeshL = CreateGeoMesh("chapaLLocal", eL, cfg);
    CompMesh *cmeshL = mixed ? static_cast<CompMesh*>(CreateLocalMixed(gmeshL, cmeshG, cfg, elCorr, nodeCorr))
                             : CreateLocalElast(gmeshL, cmeshG, cfg, elCorr, nodeCorr);
    MEFGGlobalLocalTools::LocalToGlobalCorrespondence(cmeshG, cmeshL, elCorr, nodeCorr, matOverlap, matInterface);

    // Enriched connects (on the global displacement mesh)
    CompMesh *dispMeshG = mixed ? static_cast<MixedCompMesh*>(cmeshG)->MeshVector()[0] : cmeshG;
    if (cfg.layers > 0){
        // Topological selection: element layers around the corner
        VecDouble singularPoint(2); singularPoint.setZero();
        result.nEnrichedConnects = MEFGGlobalLocalTools::SelectEnrichedConnects(
            dispMeshG, matOverlap, {matFixed, matVertical}, singularPoint, cfg.layers, enrichedConnects);
        std::cout << "  enriched connects: " << result.nEnrichedConnects << " (" << cfg.layers
                  << " layer(s) around the corner)" << std::endl;
    } else {
        // Buffer zone along the boundary with the global model (as in BubbleConvergence.cpp)
        CompMesh *dispMeshL = mixed ? static_cast<MixedCompMesh*>(cmeshL)->MeshVector()[0] : cmeshL;
        result.nEnrichedConnects = MEFGGlobalLocalTools::SelectEnrichedConnectsBuffer(
            dispMeshG, matOverlap, {matFixed, matVertical}, dispMeshL, matInterface, cfg.buffer,
            enrichedConnects, result.effectiveBuffer);
        std::cout << "  enriched connects: " << result.nEnrichedConnects << " (buffer requested = " << cfg.buffer
                  << ", effective = " << result.effectiveBuffer << ")" << std::endl;
    }
    if (result.nEnrichedConnects == 0){
        std::cerr << "No connect to enrich with eG = " << eG << ": the buffer (" << cfg.buffer
                  << ") covers the whole overlapping region. Reduce the buffer or refine the global mesh.\n";
        std::exit(1);
    }

    // The local problem has no Neumann boundary shared with the global one
    const int noNeumannOverlap = -1;
    GlobalLocalEnrichment *glElast = nullptr;
    MixedGlobalLocalEnrichment *glMixed = nullptr;
    if (mixed) glMixed = new MixedGlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu);
    else       glElast = new GlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu, false, 1.0);

    for (int it = 0; it < cfg.iterations; it++){
        const bool last = (it == cfg.iterations - 1);
        std::cout << "  -- global-local iteration " << it+1 << std::endl;

        // No strain energy for the local model (non-homogeneous Dirichlet data)
        result.local.push_back(GLConv::SolveAndEvaluate(cmeshL, SolverType::ELDLt, "local   ", form, false, cfg.Uref,
                               vtkFile((cfg.vtk && last) ? tag + "_local" : "local" + std::to_string(eL))));

        if (it == 0){
            if (mixed) MEFGGlobalLocalTools::CreateMixedEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glMixed);
            else       MEFGGlobalLocalTools::CreateEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glElast);
        }
        result.enriched.push_back(GLConv::SolveAndEvaluate(cmeshG, SolverType::ELDLt, "enriched", form, true, cfg.Uref,
                                  vtkFile((cfg.vtk && last) ? tag + "_enriched" : "enriched" + std::to_string(eL))));
    }

    // The meshes are not deleted: in the mixed model the enriched elements belong to
    // two meshes and the library has no safe ownership rule for them yet.
    return result;
}

//------------------------------------------------------------------------------
int main(int argc, char **argv){

    Config cfg;
    if (!ParseArguments(argc, argv, cfg)) return 1;
    fs::create_directories(cfg.out);

    const bool exactUref = std::isnan(cfg.Uref);
    if (exactUref) cfg.Uref = ChapaL::ExactStrainEnergy(cfg.young, cfg.nu);
    std::cout << std::setprecision(12) << "Reference strain energy Uref = " << cfg.Uref
              << (exactUref ? " (exact, Williams solution)" : " (given)") << std::defaultfloat << std::endl;

    std::map<std::string, std::vector<RunResult>> allResults;
    for (auto &form : cfg.forms){
        for (size_t r = 0; r < cfg.eG.size(); r++){
            allResults[form].push_back(RunCase(form, cfg.eG[r], cfg.eL[r], cfg));
        }
    }

    GLConv::StudyInfo info;
    info.hG = [](int n){ return 0.5/n; };
    info.hL = [](int n){ return 0.5/n; };
    info.Uref = cfg.Uref;

    std::cout << "\n\n#############################################################\n"
              << " CONVERGENCE SUMMARY (nu = " << cfg.nu << ", order = " << cfg.order
              << ", global-local iterations = " << cfg.iterations << ")\n"
              << " mixed: pressure " << cfg.pressure.Describe() << "\n"
              << " enrichment: " << (cfg.layers > 0 ? std::to_string(cfg.layers) + " layer(s) around the corner"
                                         : "buffer zone of thickness " + std::to_string(cfg.buffer)) << "\n"
              << " local and enriched: values of the last global-local iteration\n"
              << " rate = log(e_i/e_i-1)/log(h_i/h_i-1); h = hG (global), hL (local);\n"
              << " enriched: hL if the local mesh changes between the runs, hG otherwise\n"
              << " U = 1/2 sol.rhs, eU = |U - Uref|/Uref, Uref = " << std::setprecision(12) << cfg.Uref
              << std::defaultfloat << "\n"
              << "#############################################################\n";
    for (auto &form : cfg.forms){
        if (cfg.layers <= 0){
            std::cout << "\n" << form << " - effective buffer per run:";
            for (auto &run : allResults[form]) std::cout << "  (eG=" << run.eG << ") " << run.effectiveBuffer;
            std::cout << "\n";
        }
        for (const std::string model : {"global", "local", "enriched"}){
            GLConv::PrintTable(form, model, allResults[form], info);
        }
        GLConv::WriteCSV(fs::path(cfg.out) / ("convergence_" + form + ".csv"), form, allResults[form], info,
                         {{"nu", std::to_string(cfg.nu)}, {"order", std::to_string(cfg.order)},
                          {"layers", std::to_string(cfg.layers)},
                          {"buffer", std::to_string(cfg.buffer)},
                          {"pOrder", std::to_string(cfg.pressure.order)},
                          {"pDisc", std::to_string(cfg.pressure.disconnected)}});
    }
    return 0;
}
