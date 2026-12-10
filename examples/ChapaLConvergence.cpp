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
//      connects (MEFGGlobalLocalTools::SelectEnrichedConnects);
//   5. repeats 3-4 for the requested number of global-local iterations;
//   6. computes the errors of the global, local and enriched solutions with respect
//      to the exact (Williams, mode I) solution of the re-entrant corner.
// At the end it prints convergence tables and writes them to CSV files.
//
// Only the displacement field is enriched, also in the mixed formulation.
//
// Usage (all arguments optional, key=value):
//   ./chapaLConv form=both eG=2,4,8 eL=8,16,32 order=2 nu=0.3 iterations=2
//                layers=1 out=ChapaL_results vtk=0
//   form       elast | mixed | both
//   eG, eL     elements per line (each line has length 0.5, h = 0.5/n) of the
//              global and local meshes. Lists are paired run by run; a list with a
//              single value is repeated for every run. eL must be a multiple of eG
//              (nested meshes, required by the local-to-global correspondence).
//   order      geometric (and displacement) order of the elements (2: Q9)
//   E, nu      material data (plane strain)
//   iterations number of global-local iterations
//   layers     enriched region: >0 number of element layers around the corner
//              (1 reproduces the hand-picked connects of mefgGlobalLocal.cpp),
//              0 whole overlapping region
//   out        output folder (meshes, csv and vtu files)
//   vtk        1 to write .vtu files of every model (last iteration)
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

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#ifndef CHAPAL_GEO_DIR
#define CHAPAL_GEO_DIR "."
#endif

namespace fs = std::filesystem;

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
}

//------------------------------------------------------------------------------
// Configuration
//------------------------------------------------------------------------------
struct Config {
    std::vector<std::string> forms = {"elast", "mixed"};
    std::vector<int> eG = {2, 4, 8};
    std::vector<int> eL = {8, 16, 32};
    int order = 2;
    REAL young = 1.;
    REAL nu = 0.3;
    int iterations = 2;
    int layers = 0;
    std::string out = "ChapaL_results";
    bool vtk = false;
};

std::vector<int> ParseIntList(const std::string &s){
    std::vector<int> v;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) if (!item.empty()) v.push_back(std::stoi(item));
    return v;
}

void PrintUsage(){
    std::cout << "Usage: chapaLConv [form=elast|mixed|both] [eG=2,4,8] [eL=8,16,32] [order=2]\n"
              << "                  [E=1] [nu=0.3] [iterations=2] [layers=1] [out=ChapaL_results] [vtk=0]\n"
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
        else if (key == "eG") cfg.eG = ParseIntList(val);
        else if (key == "eL") cfg.eL = ParseIntList(val);
        else if (key == "order") cfg.order = std::stoi(val);
        else if (key == "E") cfg.young = std::stod(val);
        else if (key == "nu") cfg.nu = std::stod(val);
        else if (key == "iterations") cfg.iterations = std::stoi(val);
        else if (key == "layers") cfg.layers = std::stoi(val);
        else if (key == "out") cfg.out = val;
        else if (key == "vtk") cfg.vtk = (std::stoi(val) != 0);
        else { std::cerr << "Unknown option: " << key << "\n"; PrintUsage(); return false; }
    }

    // Pairs the refinement lists (a single value is broadcast)
    const size_t nRuns = std::max(cfg.eG.size(), cfg.eL.size());
    if (cfg.eG.empty() || cfg.eL.empty() ||
        (cfg.eG.size() != nRuns && cfg.eG.size() != 1) ||
        (cfg.eL.size() != nRuns && cfg.eL.size() != 1)){
        std::cerr << "eG and eL must have the same number of values (or a single one)\n";
        return false;
    }
    if (cfg.eG.size() == 1) cfg.eG.assign(nRuns, cfg.eG[0]);
    if (cfg.eL.size() == 1) cfg.eL.assign(nRuns, cfg.eL[0]);
    for (size_t i = 0; i < nRuns; i++){
        if (cfg.eG[i] <= 0 || cfg.eL[i] <= 0 || cfg.eL[i] % cfg.eG[i] != 0){
            std::cerr << "Run " << i << ": eL (" << cfg.eL[i] << ") must be a positive multiple of eG ("
                      << cfg.eG[i] << "): the local mesh must be nested in the global one.\n";
            return false;
        }
    }
    if (cfg.iterations < 1){ std::cerr << "iterations must be >= 1\n"; return false; }
    return true;
}

//------------------------------------------------------------------------------
// Results
//------------------------------------------------------------------------------
struct ModelResult {
    int ndof = 0;
    VecDouble errors = VecDouble::Zero(4);
};

struct RunResult {
    int eG = 0, eL = 0;
    int nEnrichedConnects = 0;
    ModelResult global;
    std::vector<ModelResult> local;     // one per global-local iteration
    std::vector<ModelResult> enriched;  // one per global-local iteration
};

std::vector<std::string> ErrorNames(const std::string &form){
    if (form == "elast") return {"L2(u)", "Energy", "L2(sigma)", "H1semi(u)"};
    return {"L2(u)", "L2(p)", "H1semi(u)", "L2(div u)"};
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
CompMesh *CreateGlobalElast(GeoMesh *gmesh, const Config &cfg){
    using namespace ChapaL;
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);

    auto exact = ExactSolution(cfg.young, cfg.nu);
    for (int mat : {matGlobal, matOverlap}){
        Elasticity2D *elast = new Elasticity2D(mat, cfg.young, cfg.nu, false, 1.0);
        elast->SetExactSolution(exact);
        cmesh->InsertMaterial(elast);
    }

    MatrixDouble val1(2,2); val1.setZero();
    VecDouble val2(2); val2.setZero();
    cmesh->InsertMaterial(new L2Projection(matFixed, dimension-2, BoundaryConditionType::kDirichlet, val1, val2));
    val2[1] = 1.0;
    cmesh->InsertMaterial(new L2Projection(matVertical, dimension-2, BoundaryConditionType::kDirectionalHomogeneousDirichlet, val1, val2));
    val2.setZero();

    const REAL s = sqrt(2.)/2.;
    const std::vector<std::pair<int, std::pair<REAL,REAL>>> neumann = {
        {matAB, { s,  s}}, {matBC, {-s,  s}}, {matEF, {-s, -s}}, {matFA, { s, -s}}};
    for (auto &bc : neumann){
        L2Projection *proj = new L2Projection(bc.first, dimension-1, BoundaryConditionType::kNeumann, val1, val2);
        proj->SetForcingFunction(Traction(bc.second.first, bc.second.second));
        cmesh->InsertMaterial(proj);
    }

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

    MatrixDouble val1(2,2); val1.setZero();
    VecDouble val2(2); val2.setZero();
    meshvector[0]->InsertMaterial(new L2Projection(matFixed, dimension-2, BoundaryConditionType::kDirichlet, val1, val2));
    val2[1] = 1.0;
    meshvector[0]->InsertMaterial(new L2Projection(matVertical, dimension-2, BoundaryConditionType::kDirectionalHomogeneousDirichlet, val1, val2));
    val2.setZero();

    const REAL s = sqrt(2.)/2.;
    const std::vector<std::pair<int, std::pair<REAL,REAL>>> neumann = {
        {matAB, { s,  s}}, {matBC, {-s,  s}}, {matEF, {-s, -s}}, {matFA, { s, -s}}};
    for (auto &bc : neumann){
        L2Projection *proj = new L2Projection(bc.first, dimension-1, BoundaryConditionType::kNeumann, val1, val2);
        proj->SetForcingFunction(Traction(bc.second.first, bc.second.second));
        meshvector[0]->InsertMaterial(proj);
    }
    meshvector[0]->AutoBuild();

    // Pressure space (hierarchical, linear, discontinuous)
    meshvector[1] = new CompMesh(gmesh, ApproxType::EHierarquic);
    meshvector[1]->SetDefaultOrder(1);
    meshvector[1]->InsertMaterial(new WeakForm(matGlobal, 1));
    meshvector[1]->InsertMaterial(new WeakForm(matOverlap, 1));
    MatrixDouble val4(1,1); val4.setZero();
    VecDouble val5(1); val5.setZero();
    for (int mat : {matFixed, matVertical, matAB, matBC, matEF, matFA}){
        meshvector[1]->InsertMaterial(new L2Projection(mat, 1, BoundaryConditionType::kNeumann, val4, val5));
    }
    meshvector[1]->CreateDisconnectedElements();
    meshvector[1]->AutoBuild();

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

    meshvector[1] = new CompMesh(gmesh, ApproxType::EHierarquic);
    meshvector[1]->SetDefaultOrder(1);
    meshvector[1]->InsertMaterial(new WeakForm(matLocal, 1));
    MatrixDouble val4(1,1); val4.setZero();
    VecDouble val5(1); val5.setZero();
    meshvector[1]->InsertMaterial(new L2Projection(matInterface, 1, BoundaryConditionType::kNeumann, val4, val5));
    meshvector[1]->CreateDisconnectedElements();
    meshvector[1]->AutoBuild();

    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    MixedElasticity *mixed = new MixedElasticity(matLocal, dimension, cfg.young, cfg.nu);
    mixed->SetExactSolution(ExactSolution(cfg.young, cfg.nu));
    cmesh->InsertMaterial(mixed);
    cmesh->AutoBuild();
    return cmesh;
}

//------------------------------------------------------------------------------
// Solution and error evaluation
//------------------------------------------------------------------------------
ModelResult SolveAndEvaluate(CompMesh *cmesh, SolverType solver, const std::string &label,
                  const std::string &form, const Config &cfg, const std::string &vtkName){

    LinearAnalysis an(cmesh, solver);
    an.Run();

    ModelResult res;
    an.PostProcessError(res.errors);

    EigenSpMatrix *spMat = dynamic_cast<EigenSpMatrix *>(an.GlobalMatrix());
    res.ndof = spMat ? static_cast<int>(spMat->Solution().size()) : cmesh->NGlobalDOF();

    auto names = ErrorNames(form);
    std::cout << "  [" << label << "] ndof = " << res.ndof << std::scientific << std::setprecision(4);
    for (int k = 0; k < 4; k++) std::cout << "  " << names[k] << " = " << res.errors[k];
    std::cout << std::defaultfloat << std::endl;

    if (!vtkName.empty()){
        std::vector<std::string> scalars, vectors = {"Displacement"};
        // The enriched weak forms only post-process the displacement
        if (label.rfind("enriched", 0) != 0){
            if (form == "elast") scalars = {"SigmaX", "SigmaY", "TauXY"};
            else scalars = {"Pressure"};
        }
        cmesh->ClearGraphMesh();
        VTUGenerator::PrintResults(cmesh, (fs::path(cfg.out) / vtkName).string(), scalars, vectors);
    }
    return res;
}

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

    // Global model
    GeoMesh *gmeshG = CreateGeoMesh("chapaLGlobal", eG, cfg);
    CompMesh *cmeshG = mixed ? static_cast<CompMesh*>(CreateGlobalMixed(gmeshG, cfg))
                             : CreateGlobalElast(gmeshG, cfg);
    result.global = SolveAndEvaluate(cmeshG, SolverType::ELDLt, "global"+std::to_string(eG), form, cfg,
                          cfg.vtk ? tag + "_global" : "global"+std::to_string(eG));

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
    VecDouble singularPoint(2); singularPoint.setZero();
    result.nEnrichedConnects = MEFGGlobalLocalTools::SelectEnrichedConnects(
        dispMeshG, matOverlap, {matFixed, matVertical}, singularPoint, cfg.layers, enrichedConnects);
    std::cout << "  enriched connects: " << result.nEnrichedConnects
              << (cfg.layers > 0 ? " (" + std::to_string(cfg.layers) + " layer(s) around the corner)"
                                 : std::string(" (whole overlapping region)")) << std::endl;

    // The local problem has no Neumann boundary shared with the global one
    const int noNeumannOverlap = -1;
    GlobalLocalEnrichment *glElast = nullptr;
    MixedGlobalLocalEnrichment *glMixed = nullptr;
    if (mixed) glMixed = new MixedGlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu);
    else       glElast = new GlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu, false, 1.0);

    for (int it = 0; it < cfg.iterations; it++){
        const bool last = (it == cfg.iterations - 1);
        std::cout << "  -- global-local iteration " << it+1 << std::endl;

        result.local.push_back(SolveAndEvaluate(cmeshL, SolverType::ELDLt, "local   " , form, cfg,
                                     (cfg.vtk && last) ? tag + "_local" : "local" + std::to_string(eL)));

        if (it == 0){
            if (mixed) MEFGGlobalLocalTools::CreateMixedEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glMixed);
            else       MEFGGlobalLocalTools::CreateEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glElast);
        }
        result.enriched.push_back(SolveAndEvaluate(cmeshG, SolverType::ELU, "enriched", form, cfg,
                                        (cfg.vtk && last) ? tag + "_enriched" : "enriched" + std::to_string(eL)));
    }

    // The meshes are not deleted: in the mixed model the enriched elements belong to
    // two meshes and the library has no safe ownership rule for them yet.
    return result;
}

//------------------------------------------------------------------------------
// Convergence tables
//------------------------------------------------------------------------------

/// Convergence rate between two runs: log(e1/e0)/log(h1/h0). NaN when h does not change.
REAL Rate(REAL e0, REAL e1, REAL h0, REAL h1){
    if (e0 <= 0. || e1 <= 0. || std::abs(h1/h0 - 1.) < 1.e-12) return std::nan("");
    return std::log(e1/e0) / std::log(h1/h0);
}

/// Mesh sizes (previous, current) used for the rate between two runs:
/// hG for the global model, hL for the local one. For the enriched model, hL when
/// the local mesh changes between the two runs, hG otherwise (local mesh fixed).
std::pair<REAL,REAL> RateMeshSizes(const std::string &model, const RunResult &prev, const RunResult &cur){
    const bool useGlobal = (model == "global") || (model == "enriched" && prev.eL == cur.eL);
    if (useGlobal) return {0.5/prev.eG, 0.5/cur.eG};
    return {0.5/prev.eL, 0.5/cur.eL};
}

const ModelResult &ResultOf(const RunResult &run, const std::string &model){
    if (model == "global") return run.global;
    if (model == "local")  return run.local.back();
    return run.enriched.back();
}

void PrintTable(const std::string &form, const std::string &model, const std::vector<RunResult> &runs){
    auto names = ErrorNames(form);

    std::cout << "\n" << form << " - " << model << "\n";
    std::cout << std::setw(5) << "eG" << std::setw(5) << "eL" << std::setw(9) << "ndof";
    for (auto &n : names) std::cout << std::setw(13) << n << std::setw(7) << "rate";
    std::cout << "\n";

    for (size_t r = 0; r < runs.size(); r++){
        const ModelResult &res = ResultOf(runs[r], model);
        std::cout << std::setw(5) << runs[r].eG << std::setw(5) << runs[r].eL << std::setw(9) << res.ndof;
        for (int k = 0; k < 4; k++){
            std::cout << std::setw(13) << std::scientific << std::setprecision(4) << res.errors[k] << std::defaultfloat;
            REAL rate = std::nan("");
            if (r > 0){
                auto h = RateMeshSizes(model, runs[r-1], runs[r]);
                rate = Rate(ResultOf(runs[r-1], model).errors[k], res.errors[k], h.first, h.second);
            }
            if (std::isnan(rate)) std::cout << std::setw(7) << "-";
            else std::cout << std::setw(7) << std::fixed << std::setprecision(2) << rate << std::defaultfloat;
        }
        std::cout << "\n";
    }
}

void WriteCSV(const std::string &form, const std::vector<RunResult> &runs, const Config &cfg){
    fs::path file = fs::path(cfg.out) / ("convergence_" + form + ".csv");
    std::ofstream csv(file);
    auto names = ErrorNames(form);
    csv << "formulation,eG,eL,hG,hL,nu,order,layers,enrichedConnects,model,iteration,ndof";
    for (auto &n : names) csv << "," << n;
    csv << "\n" << std::setprecision(10);

    auto line = [&](const RunResult &run, const std::string &model, int it, const ModelResult &res){
        csv << form << "," << run.eG << "," << run.eL << "," << 0.5/run.eG << "," << 0.5/run.eL << ","
            << cfg.nu << "," << cfg.order << "," << cfg.layers << "," << run.nEnrichedConnects << ","
            << model << "," << it << "," << res.ndof;
        for (int k = 0; k < 4; k++) csv << "," << res.errors[k];
        csv << "\n";
    };
    for (auto &run : runs){
        line(run, "global", 0, run.global);
        for (size_t it = 0; it < run.local.size(); it++)    line(run, "local", it+1, run.local[it]);
        for (size_t it = 0; it < run.enriched.size(); it++) line(run, "enriched", it+1, run.enriched[it]);
    }
    std::cout << "\nResults written to " << file.string() << std::endl;
}

//------------------------------------------------------------------------------
int main(int argc, char **argv){

    Config cfg;
    if (!ParseArguments(argc, argv, cfg)) return 1;
    fs::create_directories(cfg.out);

    if (cfg.order < 2){
        std::cout << "Warning: order = " << cfg.order << ". The mixed formulation uses linear "
                     "discontinuous pressure, which is not stable with linear displacements.\n";
    }

    std::map<std::string, std::vector<RunResult>> allResults;
    for (auto &form : cfg.forms){
        for (size_t r = 0; r < cfg.eG.size(); r++){
            allResults[form].push_back(RunCase(form, cfg.eG[r], cfg.eL[r], cfg));
        }
    }

    std::cout << "\n\n#############################################################\n"
              << " CONVERGENCE SUMMARY (nu = " << cfg.nu << ", order = " << cfg.order
              << ", global-local iterations = " << cfg.iterations << ")\n"
              << " local and enriched: values of the last global-local iteration\n"
              << " rate = log(e_i/e_i-1)/log(h_i/h_i-1); h = hG (global), hL (local);\n"
              << " enriched: hL if the local mesh changes between the runs, hG otherwise\n"
              << "#############################################################\n";
    for (auto &form : cfg.forms){
        for (const std::string model : {"global", "local", "enriched"}){
            PrintTable(form, model, allResults[form]);
        }
        WriteCSV(form, allResults[form], cfg);
    }
    return 0;
}
