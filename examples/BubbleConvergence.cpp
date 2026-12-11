//------------------------------------------------------------------------------
// Unit square with a "bubble": convergence study of the global-local enriched FEM
//------------------------------------------------------------------------------
// Problem: plane strain linear elasticity on the unit square [0,1]x[0,1], fixed on
// the whole boundary, with the manufactured (trigonometric) solution
//
//     u_x = u_y = A * B(x,y),     B = [ sin(pi x) sin(pi y) ]^m
//
// B is a bubble centred at (0.5, 0.5): it vanishes on the boundary and, for large m,
// is concentrated around the centre (width ~ 1/(pi sqrt(m)): m = 10 keeps 97% of
// the peak inside [0.25, 0.75]^2). The body force f = -div sigma(u) is computed
// analytically.
//
// The local model is a square of side L centred at (xc, yc), completely immersed in
// the global model: its whole boundary receives Dirichlet data interpolated from
// the global (or enriched) solution. The enrichment of the global model can leave a
// buffer zone: the part of the overlapping region closer than `buffer` to the
// local boundary, where no global connect is enriched.
//
// For each pair of refinement levels (global, local) and each formulation
//   - elast : displacement formulation (Elasticity2D + GlobalLocalEnrichment)
//   - mixed : u-p formulation          (MixedElasticity + MixedGlobalLocalEnrichment)
// the program solves the global, local and enriched models (global-local
// iterations), computes the errors with respect to the exact solution and the
// strain energy U = 1/2 sol.rhs of the global and enriched models with its relative
// error |U - Uref|/Uref, and prints convergence tables (also written to CSV files).
//
// Usage (all arguments optional, key=value):
//   ./bubbleConv form=both eG=4,8,16 eL=8,16,32 L=0.5 buffer=0 m=10
//   form       elast | mixed | both
//   eG, eL     elements per unit length of the global and local meshes
//              (h = 1/eG, 1/eL). Lists are paired run by run; a list with a single
//              value is repeated for every run. eL must be a multiple of eG.
//              The local domain must be aligned with the global mesh: L*eG and
//              (xc - L/2)*eG, (yc - L/2)*eG must be integers.
//   L          side of the local (overlapping) square
//   xc, yc     centre of the local square (default 0.5, 0.5: the bubble centre)
//   buffer     thickness of the buffer zone (no enrichment) inside the overlapping
//              region, measured from the local boundary. The enrichment is defined
//              by global elements, so the buffer obtained is rounded up to whole
//              global elements (reported as "effective buffer"). 0: enrich every
//              connect of the overlapping region not shared with the rest of the
//              global mesh.
//   m, A       exponent and amplitude of the bubble
//   order      geometric (and displacement) order of the elements (2: Q9)
//   E, nu      material data (plane strain)
//   iterations number of global-local iterations
//   pOrder     order of the pressure space of the mixed formulation (hierarchical
//              shape functions; 0 = constant per element)
//   pDisc      1: discontinuous pressure, 0: continuous pressure
//   Uref       reference strain energy. Default: 1/2 int sigma(u):eps(u) of the
//              exact solution, computed with a fine Gauss quadrature
//   out        output folder (meshes, csv and vtu files)
//   vtk        1 to write .vtu files of every model (last iteration)
//
// Strain energy: U = 1/2 sol.rhs (as in mef.cpp / mefgGlobalLocal.cpp) for the
// global and enriched models. Not computed for the local model, whose Dirichlet
// data are not homogeneous.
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
#include <cmath>
#include <filesystem>
#include <iomanip>

#ifndef BUBBLE_GEO_DIR
#define BUBBLE_GEO_DIR "."
#endif

namespace fs = std::filesystem;
using GLConv::ModelResult;
using GLConv::RunResult;

//------------------------------------------------------------------------------
// Problem data
//------------------------------------------------------------------------------
namespace Bubble {

    const int dimension = 2;

    // Global mesh materials (bubbleGlobal.geo)
    const int matGlobal   = 1;
    const int matOverlap  = 2;   // overlapping region
    const int matBoundary = 3;   // outer boundary, homogeneous Dirichlet

    // Local mesh materials (bubbleLocal.geo)
    const int matLocal     = 1;
    const int matInterface = 2;  // boundary with the global model

    /// Bubble B = (sin(pi x) sin(pi y))^m and its first and second derivatives
    struct BubbleValues { REAL B, Bx, By, Bxx, Byy, Bxy; };

    BubbleValues Evaluate(int m, REAL x, REAL y){
        const REAL S = sin(M_PI*x), T = sin(M_PI*y);
        const REAL Cx = cos(M_PI*x), Cy = cos(M_PI*y);
        const REAL Sm = pow(S, m), Tm = pow(T, m);
        const REAL Sm1 = pow(S, m-1), Tm1 = pow(T, m-1);
        // (m-1) S^(m-2): zero for m = 1 (avoids 0 * inf on the boundary)
        const REAL Sm2 = (m > 1) ? (m-1)*pow(S, m-2) : 0.;
        const REAL Tm2 = (m > 1) ? (m-1)*pow(T, m-2) : 0.;
        const REAL pi2 = M_PI*M_PI;

        BubbleValues v;
        v.B   = Sm*Tm;
        v.Bx  = m*M_PI*Sm1*Cx*Tm;
        v.By  = m*M_PI*Sm*Tm1*Cy;
        v.Bxx = m*pi2*Tm*(Sm2*Cx*Cx - Sm);
        v.Byy = m*pi2*Sm*(Tm2*Cy*Cy - Tm);
        v.Bxy = m*m*pi2*Sm1*Cx*Tm1*Cy;
        return v;
    }

    /// Lame constants (plane strain), shared by Elasticity2D (planestress = false)
    /// and MixedElasticity (sigma = 2G dev(eps) + K tr(eps) I, K = E/(3(1-2nu)))
    void Lame(REAL young, REAL nu, REAL &lambda, REAL &mu){
        lambda = young*nu/((1.+nu)*(1.-2.*nu));
        mu = young/(2.*(1.+nu));
    }

    /// Exact displacement u_x = u_y = A B and its gradient gradU(i,j) = du_i/dx_j
    std::function<void (const VecDouble &, VecDouble &, MatrixDouble &)> ExactSolution(int m, REAL amp){
        return [m, amp](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
            BubbleValues v = Evaluate(m, coord[0], coord[1]);
            u[0] = amp*v.B;
            u[1] = amp*v.B;
            gradU(0,0) = amp*v.Bx;  gradU(0,1) = amp*v.By;
            gradU(1,0) = amp*v.Bx;  gradU(1,1) = amp*v.By;
        };
    }

    /// Body force f = -div sigma = -[ mu lap(u) + (lambda+mu) grad(div u) ]
    std::function<void (const VecDouble &, VecDouble &)> BodyForce(int m, REAL amp, REAL young, REAL nu){
        REAL lambda, mu;
        Lame(young, nu, lambda, mu);
        return [m, amp, lambda, mu](const VecDouble &coord, VecDouble &force){
            BubbleValues v = Evaluate(m, coord[0], coord[1]);
            const REAL lap = v.Bxx + v.Byy;
            force[0] = -amp*(mu*lap + (lambda+mu)*(v.Bxx + v.Bxy));
            force[1] = -amp*(mu*lap + (lambda+mu)*(v.Bxy + v.Byy));
        };
    }

    /// Exact strain energy U = 1/2 int sigma:eps (composite Gauss, 5 points per
    /// sub-interval). Also returns W = 1/2 int f.u, which must be equal to U
    /// (Clapeyron, homogeneous Dirichlet data): a check of the body force.
    REAL ExactStrainEnergy(int m, REAL amp, REAL young, REAL nu, REAL &halfWorkOfF){
        REAL lambda, mu;
        Lame(young, nu, lambda, mu);
        auto force = BodyForce(m, amp, young, nu);
        std::vector<REAL> pts, wts;
        GLConv::CompositeGauss(0., 1., 64, pts, wts);
        VecDouble x(2), f(2);
        REAL U = 0., W = 0.;
        for (size_t i = 0; i < pts.size(); i++){
            for (size_t j = 0; j < pts.size(); j++){
                BubbleValues v = Evaluate(m, pts[i], pts[j]);
                const REAL exx = amp*v.Bx, eyy = amp*v.By;
                const REAL gxy = amp*(v.By + v.Bx);           // engineering shear strain
                const REAL div = exx + eyy;
                const REAL energyDensity = 0.5*(lambda*div*div + 2.*mu*(exx*exx + eyy*eyy) + mu*gxy*gxy);
                x[0] = pts[i]; x[1] = pts[j];
                force(x, f);
                U += energyDensity * wts[i]*wts[j];
                W += 0.5*(f[0] + f[1])*amp*v.B * wts[i]*wts[j];
            }
        }
        halfWorkOfF = W;
        return U;
    }
}

//------------------------------------------------------------------------------
// Configuration
//------------------------------------------------------------------------------
struct Config {
    std::vector<std::string> forms = {"elast", "mixed"};
    std::vector<int> eG = {8, 16, 32, 64};
    std::vector<int> eL = {16, 32, 64, 128};
    REAL L = 0.5;                     // side of the local square
    REAL xc = 0.5, yc = 0.5;          // centre of the local square
    REAL buffer = 0.125;                 // thickness of the buffer zone
    int m = 10;                       // bubble exponent
    REAL amp = 1.;                    // bubble amplitude
    int order = 2;
    REAL young = 1.;
    REAL nu = 0.3;
    int iterations = 2;
    GLConv::PressureSpace pressure;   // pOrder = 1, pDisc = 1
    REAL Uref = GLConv::NaN();        // NaN: computed from the exact solution
    std::string out = "Bubble_results";
    bool vtk = true;
};

void PrintUsage(){
    std::cout << "Usage: bubbleConv [form=elast|mixed|both] [eG=4,8,16,32] [eL=8,16,32,64]\n"
              << "                  [L=0.5] [xc=0.5] [yc=0.5] [buffer=0] [m=10] [A=1]\n"
              << "                  [order=2] [E=1] [nu=0.3] [iterations=2] [pOrder=1] [pDisc=1]\n"
              << "                  [Uref=<exact>] [out=Bubble_results] [vtk=0]\n"
              << "See the header of examples/BubbleConvergence.cpp for details.\n";
}

/// Number of elements of size 1/n in a segment of length len; -1 if not integer
int ElementsIn(REAL len, int n){
    const REAL v = len*n;
    const long r = std::lround(v);
    if (std::abs(v - r) > 1.e-8 || r < 0) return -1;
    return static_cast<int>(r);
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
        else if (key == "L") cfg.L = std::stod(val);
        else if (key == "xc") cfg.xc = std::stod(val);
        else if (key == "yc") cfg.yc = std::stod(val);
        else if (key == "buffer") cfg.buffer = std::stod(val);
        else if (key == "m") cfg.m = std::stoi(val);
        else if (key == "A") cfg.amp = std::stod(val);
        else if (key == "order") cfg.order = std::stoi(val);
        else if (key == "E") cfg.young = std::stod(val);
        else if (key == "nu") cfg.nu = std::stod(val);
        else if (key == "iterations") cfg.iterations = std::stoi(val);
        else if (GLConv::ParsePressureOption(key, val, cfg.pressure)) {}
        else if (key == "Uref") cfg.Uref = std::stod(val);
        else if (key == "out") cfg.out = val;
        else if (key == "vtk") cfg.vtk = (std::stoi(val) != 0);
        else { std::cerr << "Unknown option: " << key << "\n"; PrintUsage(); return false; }
    }

    if (!GLConv::PairRefinementLists(cfg.eG, cfg.eL)) return false;
    if (cfg.iterations < 1){ std::cerr << "iterations must be >= 1\n"; return false; }
    if (cfg.m < 1){ std::cerr << "m must be >= 1\n"; return false; }

    // The local square must be immersed in the global one
    const REAL x1 = cfg.xc - 0.5*cfg.L, x2 = cfg.xc + 0.5*cfg.L;
    const REAL y1 = cfg.yc - 0.5*cfg.L, y2 = cfg.yc + 0.5*cfg.L;
    if (cfg.L <= 0. || x1 <= 0. || y1 <= 0. || x2 >= 1. || y2 >= 1.){
        std::cerr << "The local square [" << x1 << "," << x2 << "]x[" << y1 << "," << y2
                  << "] must be strictly inside the unit square\n";
        return false;
    }
    // ... and aligned with the global mesh (nested meshes)
    for (size_t r = 0; r < cfg.eG.size(); r++){
        const int n = cfg.eG[r];
        if (ElementsIn(x1, n) < 1 || ElementsIn(cfg.L, n) < 1 || ElementsIn(1.-x2, n) < 1 ||
            ElementsIn(y1, n) < 1 || ElementsIn(1.-y2, n) < 1){
            std::cerr << "Run " << r << ": with eG = " << n << " (h = " << 1./n << ") the local square ["
                      << x1 << "," << x2 << "]x[" << y1 << "," << y2 << "] is not aligned with the global\n"
                      << "mesh (L*eG, (xc-L/2)*eG, (yc-L/2)*eG must be integers, with at least one element\n"
                      << "between the local square and the outer boundary).\n";
            return false;
        }
    }
    if (cfg.buffer < 0.){ std::cerr << "buffer must be >= 0\n"; return false; }
    // The buffer is rounded up to whole global elements: at least one global element
    // (per direction) of the overlapping region must remain outside it
    for (size_t r = 0; r < cfg.eG.size(); r++){
        const int n = cfg.eG[r];
        const int bufferLayers = static_cast<int>(std::ceil(cfg.buffer*n - 1.e-8));
        if (ElementsIn(cfg.L, n) - 2*bufferLayers < 1){
            std::cerr << "Run " << r << ": with eG = " << n << " the buffer " << cfg.buffer << " (rounded up to "
                      << bufferLayers << " global element(s) = " << static_cast<REAL>(bufferLayers)/n
                      << ") covers the whole local square of side " << cfg.L << ": nothing would be enriched.\n"
                      << "Reduce the buffer or refine the global mesh.\n";
            return false;
        }
    }
    if (std::find(cfg.forms.begin(), cfg.forms.end(), "mixed") != cfg.forms.end()){
        if (!GLConv::CheckPressureSpace(cfg.pressure, cfg.order)) return false;
    }
    return true;
}

//------------------------------------------------------------------------------
// Meshes
//------------------------------------------------------------------------------
GeoMesh *GenerateAndRead(const std::string &geoName, const std::string &mshName,
                         const std::map<std::string, double> &params, const Config &cfg){
    fs::path meshDir = fs::path(cfg.out) / "meshes";
    fs::create_directories(meshDir);
    std::string geoFile = (fs::path(BUBBLE_GEO_DIR) / (geoName + ".geo")).string();
    std::string mshFile = (meshDir / (mshName + ".msh")).string();
    if (!GmshTools::GenerateMesh(geoFile, mshFile, Bubble::dimension, cfg.order, params)) PanicButton();
    GeoMesh *gmesh = new GeoMesh();
    GmshTools::Read(*gmesh, mshFile);
    return gmesh;
}

/// Global mesh: elements of size 1/eG, overlapping region = local square
GeoMesh *CreateGlobalGeoMesh(int eG, const Config &cfg){
    const REAL x1 = cfg.xc - 0.5*cfg.L, x2 = cfg.xc + 0.5*cfg.L;
    const REAL y1 = cfg.yc - 0.5*cfg.L, y2 = cfg.yc + 0.5*cfg.L;
    std::map<std::string, double> params = {
        {"x1", x1}, {"x2", x2}, {"y1", y1}, {"y2", y2},
        {"nx0", ElementsIn(x1, eG)}, {"nx1", ElementsIn(cfg.L, eG)}, {"nx2", ElementsIn(1.-x2, eG)},
        {"ny0", ElementsIn(y1, eG)}, {"ny1", ElementsIn(cfg.L, eG)}, {"ny2", ElementsIn(1.-y2, eG)}};
    std::ostringstream name;
    name << "bubbleGlobal_n" << eG << "_o" << cfg.order << "_L" << cfg.L << "_c" << cfg.xc << "_" << cfg.yc;
    return GenerateAndRead("bubbleGlobal", name.str(), params, cfg);
}

/// Local mesh: the local square with elements of size 1/eL
GeoMesh *CreateLocalGeoMesh(int eL, const Config &cfg){
    const REAL x1 = cfg.xc - 0.5*cfg.L, x2 = cfg.xc + 0.5*cfg.L;
    const REAL y1 = cfg.yc - 0.5*cfg.L, y2 = cfg.yc + 0.5*cfg.L;
    const int n = std::max(1, static_cast<int>(std::lround(cfg.L*eL)));
    std::map<std::string, double> params = {
        {"x1", x1}, {"x2", x2}, {"y1", y1}, {"y2", y2}, {"nx", n}, {"ny", n}};
    std::ostringstream name;
    name << "bubbleLocal_n" << eL << "_o" << cfg.order << "_L" << cfg.L << "_c" << cfg.xc << "_" << cfg.yc;
    return GenerateAndRead("bubbleLocal", name.str(), params, cfg);
}

//------------------------------------------------------------------------------
// Displacement formulation (Elasticity2D)
//------------------------------------------------------------------------------
void InsertGlobalBCs(CompMesh *cmesh){
    MatrixDouble val1(2,2); val1.setZero();
    VecDouble val2(2); val2.setZero();
    cmesh->InsertMaterial(new L2Projection(Bubble::matBoundary, Bubble::dimension-1,
                                           BoundaryConditionType::kDirichlet, val1, val2));
}

CompMesh *CreateGlobalElast(GeoMesh *gmesh, const Config &cfg){
    using namespace Bubble;
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);
    for (int mat : {matGlobal, matOverlap}){
        Elasticity2D *elast = new Elasticity2D(mat, cfg.young, cfg.nu, false, 1.0);
        elast->SetExactSolution(ExactSolution(cfg.m, cfg.amp));
        elast->SetForcingFunction(BodyForce(cfg.m, cfg.amp, cfg.young, cfg.nu));
        cmesh->InsertMaterial(elast);
    }
    InsertGlobalBCs(cmesh);
    cmesh->AutoBuild();
    return cmesh;
}

CompMesh *CreateLocalElast(GeoMesh *gmesh, CompMesh *cmeshG, const Config &cfg,
                           std::map<int,int> &elCorr, std::map<int, MatrixDouble> &nodeCorr){
    using namespace Bubble;
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);
    Elasticity2D *elast = new Elasticity2D(matLocal, cfg.young, cfg.nu, false, 1.0);
    elast->SetExactSolution(ExactSolution(cfg.m, cfg.amp));
    elast->SetForcingFunction(BodyForce(cfg.m, cfg.amp, cfg.young, cfg.nu));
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
    using namespace Bubble;
    std::vector<CompMesh *> meshvector(2);

    meshvector[0] = new CompMesh(gmesh, ApproxType::EIsoparametric);
    meshvector[0]->InsertMaterial(new WeakForm(matGlobal, 2));
    meshvector[0]->InsertMaterial(new WeakForm(matOverlap, 2));
    InsertGlobalBCs(meshvector[0]);
    meshvector[0]->AutoBuild();

    meshvector[1] = GLConv::CreatePressureMesh(gmesh, {matGlobal, matOverlap}, {matBoundary}, cfg.pressure);

    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    for (int mat : {matGlobal, matOverlap}){
        MixedElasticity *mixed = new MixedElasticity(mat, dimension, cfg.young, cfg.nu);
        mixed->SetExactSolution(ExactSolution(cfg.m, cfg.amp));
        mixed->SetForcingFunction(BodyForce(cfg.m, cfg.amp, cfg.young, cfg.nu));
        cmesh->InsertMaterial(mixed);
    }
    cmesh->AutoBuild();
    return cmesh;
}

MixedCompMesh *CreateLocalMixed(GeoMesh *gmesh, CompMesh *cmeshG, const Config &cfg,
                                std::map<int,int> &elCorr, std::map<int, MatrixDouble> &nodeCorr){
    using namespace Bubble;
    std::vector<CompMesh *> meshvector(2);

    meshvector[0] = new CompMesh(gmesh, ApproxType::EIsoparametric);
    meshvector[0]->InsertMaterial(new WeakForm(matLocal, 2));
    meshvector[0]->InsertMaterial(new InterpolatedBC(matInterface, dimension-1, 2, BoundaryConditionType::kDirichlet,
                                                     &elCorr, &nodeCorr, cmeshG));
    meshvector[0]->AutoBuild();

    meshvector[1] = GLConv::CreatePressureMesh(gmesh, {matLocal}, {matInterface}, cfg.pressure);

    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    MixedElasticity *mixed = new MixedElasticity(matLocal, dimension, cfg.young, cfg.nu);
    mixed->SetExactSolution(ExactSolution(cfg.m, cfg.amp));
    mixed->SetForcingFunction(BodyForce(cfg.m, cfg.amp, cfg.young, cfg.nu));
    cmesh->InsertMaterial(mixed);
    cmesh->AutoBuild();
    return cmesh;
}

//------------------------------------------------------------------------------
// One run (pair of refinement levels)
//------------------------------------------------------------------------------
RunResult RunCase(const std::string &form, int eG, int eL, const Config &cfg){
    using namespace Bubble;
    const bool mixed = (form == "mixed");

    RunResult result;
    result.eG = eG;
    result.eL = eL;

    std::cout << "\n=============================================================\n"
              << " " << form << ": global h = 1/" << eG << ", local h = 1/" << eL << "\n"
              << "=============================================================\n";

    const std::string tag = form + "_G" + std::to_string(eG) + "_L" + std::to_string(eL);
    auto vtkFile = [&](const std::string &suffix, bool write){
        return write ? (fs::path(cfg.out) / (tag + suffix)).string() : std::string();
    };

    // Global model
    GeoMesh *gmeshG = CreateGlobalGeoMesh(eG, cfg);
    CompMesh *cmeshG = mixed ? static_cast<CompMesh*>(CreateGlobalMixed(gmeshG, cfg))
                             : CreateGlobalElast(gmeshG, cfg);
    result.global = GLConv::SolveAndEvaluate(cmeshG, SolverType::ELDLt, "global  ", form, true, cfg.Uref,
                                             vtkFile("_global", cfg.vtk));

    // Local model and local-to-global correspondence
    std::map<int,int> elCorr;
    std::map<int, MatrixDouble> nodeCorr;
    std::map<int,int> enrichedConnects;

    GeoMesh *gmeshL = CreateLocalGeoMesh(eL, cfg);
    CompMesh *cmeshL = mixed ? static_cast<CompMesh*>(CreateLocalMixed(gmeshL, cmeshG, cfg, elCorr, nodeCorr))
                             : CreateLocalElast(gmeshL, cmeshG, cfg, elCorr, nodeCorr);
    MEFGGlobalLocalTools::LocalToGlobalCorrespondence(cmeshG, cmeshL, elCorr, nodeCorr, matOverlap, matInterface);

    // Enriched connects (global displacement mesh), outside the buffer zone
    CompMesh *dispMeshG = mixed ? static_cast<MixedCompMesh*>(cmeshG)->MeshVector()[0] : cmeshG;
    CompMesh *dispMeshL = mixed ? static_cast<MixedCompMesh*>(cmeshL)->MeshVector()[0] : cmeshL;
    result.nEnrichedConnects = MEFGGlobalLocalTools::SelectEnrichedConnectsBuffer(
        dispMeshG, matOverlap, {matBoundary}, dispMeshL, matInterface, cfg.buffer,
        enrichedConnects, result.effectiveBuffer);
    std::cout << "  enriched connects: " << result.nEnrichedConnects << " (buffer requested = " << cfg.buffer
              << ", effective = " << result.effectiveBuffer << ")" << std::endl;
    if (result.nEnrichedConnects == 0){
        std::cerr << "No connect to enrich: reduce the buffer or refine the global mesh\n";
        PanicButton();
    }

    // The local problem has no Neumann boundary shared with the global one
    const int noNeumannOverlap = -1;
    GlobalLocalEnrichment *glElast = nullptr;
    MixedGlobalLocalEnrichment *glMixed = nullptr;
    auto bodyForce = BodyForce(cfg.m, cfg.amp, cfg.young, cfg.nu);
    if (mixed){
        glMixed = new MixedGlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu);
        glMixed->SetForcingFunction(bodyForce);
    } else {
        glElast = new GlobalLocalEnrichment(matOverlap, dimension, cfg.young, cfg.nu, false, 1.0);
        glElast->SetForcingFunction(bodyForce);
    }

    for (int it = 0; it < cfg.iterations; it++){
        const bool last = (it == cfg.iterations - 1);
        std::cout << "  -- global-local iteration " << it+1 << std::endl;

        // No strain energy for the local model (non-homogeneous Dirichlet data)
        result.local.push_back(GLConv::SolveAndEvaluate(cmeshL, SolverType::ELDLt, "local   ", form, false, cfg.Uref,
                                                        vtkFile("_local", cfg.vtk && last)));
        if (it == 0){
            if (mixed) MEFGGlobalLocalTools::CreateMixedEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glMixed);
            else       MEFGGlobalLocalTools::CreateEnrichedModel(cmeshG, cmeshL, elCorr, nodeCorr, enrichedConnects, noNeumannOverlap, glElast);
        }
        result.enriched.push_back(GLConv::SolveAndEvaluate(cmeshG, SolverType::ELDLt, "enriched", form, true, cfg.Uref,
                                                           vtkFile("_enriched", cfg.vtk && last)));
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

    // Reference strain energy
    REAL halfWork = 0.;
    const REAL Uexact = Bubble::ExactStrainEnergy(cfg.m, cfg.amp, cfg.young, cfg.nu, halfWork);
    std::cout << std::setprecision(14)
              << "Exact strain energy 1/2 int sigma:eps = " << Uexact << "\n"
              << "Check (Clapeyron)   1/2 int f.u       = " << halfWork
              << "   (relative difference " << std::abs(halfWork - Uexact)/std::abs(Uexact) << ")\n";
    const bool exactUref = std::isnan(cfg.Uref);
    if (exactUref) cfg.Uref = Uexact;
    std::cout << "Reference strain energy Uref = " << cfg.Uref << (exactUref ? " (exact)" : " (given)")
              << std::defaultfloat << std::endl;

    std::map<std::string, std::vector<RunResult>> allResults;
    for (auto &form : cfg.forms){
        for (size_t r = 0; r < cfg.eG.size(); r++){
            allResults[form].push_back(RunCase(form, cfg.eG[r], cfg.eL[r], cfg));
        }
    }

    GLConv::StudyInfo info;
    info.hG = [](int n){ return 1./n; };
    info.hL = [](int n){ return 1./n; };
    info.Uref = cfg.Uref;

    std::cout << "\n\n#############################################################\n"
              << " CONVERGENCE SUMMARY - bubble m = " << cfg.m << ", A = " << cfg.amp
              << ", nu = " << cfg.nu << ", order = " << cfg.order << "\n"
              << " local square: side " << cfg.L << ", centre (" << cfg.xc << ", " << cfg.yc << ")"
              << ", buffer = " << cfg.buffer << "\n"
              << " global-local iterations = " << cfg.iterations
              << "; mixed: pressure " << cfg.pressure.Describe() << "\n"
              << " local and enriched: values of the last global-local iteration\n"
              << " rate = log(e_i/e_i-1)/log(h_i/h_i-1); h = hG (global), hL (local);\n"
              << " enriched: hL if the local mesh changes between the runs, hG otherwise\n"
              << " U = 1/2 sol.rhs, eU = |U - Uref|/Uref, Uref = " << std::setprecision(14) << cfg.Uref
              << std::defaultfloat << "\n"
              << "#############################################################\n";
    for (auto &form : cfg.forms){
        std::cout << "\n" << form << " - effective buffer per run:";
        for (auto &run : allResults[form]) std::cout << "  (eG=" << run.eG << ") " << run.effectiveBuffer;
        std::cout << "\n";
        for (const std::string model : {"global", "local", "enriched"}){
            GLConv::PrintTable(form, model, allResults[form], info);
        }
        GLConv::WriteCSV(fs::path(cfg.out) / ("convergence_" + form + ".csv"), form, allResults[form], info,
                         {{"nu", std::to_string(cfg.nu)}, {"order", std::to_string(cfg.order)},
                          {"m", std::to_string(cfg.m)}, {"A", std::to_string(cfg.amp)},
                          {"L", std::to_string(cfg.L)}, {"xc", std::to_string(cfg.xc)},
                          {"yc", std::to_string(cfg.yc)}, {"buffer", std::to_string(cfg.buffer)},
                          {"pOrder", std::to_string(cfg.pressure.order)},
                          {"pDisc", std::to_string(cfg.pressure.disconnected)}});
    }
    return 0;
}
