//------------------------------------------------------------------------------
// Arlequin method with two overlapping meshes: one dimensional Poisson problem
//
//     -u'' = f in (0,1),   u(0) = 0, u(1) = 1,   u(x) = sin(pi x) + x,
//
// solved with a global (coarse) model on (0,1) and a local (fine) model on the patch (a,b),
// glued by Lagrange multipliers in the gluing zones of thickness l at both ends of the patch
// (see Mesh/Arlequin.h). The energies are weighted by alpha_0 + alpha_1 = 1 (linear ramp in the
// gluing zones, alpha_0 = eps in the rest of the patch).
//
// Convergence study: elements of order 1 to 3, isoparametric or hierarchical, with coincident
// (same elements in the patch), nested (local elements = global elements / 2) or non-matching
// meshes, and the L2 and H1 couplings, without stabilization, with the GLS stabilization
// (L2stab, H1stab: tau int L(mu) r) or with the stabilization by the gradient of the residual
// (L2grad, H1grad: tau int grad(mu) . grad(r)); the residual r is that of the local model, of the
// global model or their average (see Mesh/Arlequin.h). Each line of the tables gives the errors of
// the Arlequin solution (u_0 outside the patch, u_1 in the patch), the gap ||u_0 - u_1|| in the
// gluing zone and the error of the multiplier (L2 coupling: the exact multiplier is
// lambda = -alpha_1' u').
//
// Usage: arlequin1D [order] [approx: iso|hier] [mesh: coincident|nested|nonmatching]
//                   [coupling: L2|H1|L2stab|H1stab|L2grad|H1grad]
//                   [stabilization coefficient c: tau = c h^2 (GLS), c h^4 (gradient)]
//                   [residual: local|global|both] [power q of h in tau = c h^q of the gradient form, default 4]
//                   [multiplier space: local|global, default local]
// Without arguments every combination is run. The results of the finest mesh of every case are
// written to results_arlequin1D/<case>_{global,local,multiplier}0.vtu and <case>.dat, with
// <case> = p<order>_<iso|hier>_<mesh>_<coupling>[_<residual>][_globalmult]: u_0, u_1 and the Lagrange multiplier lambda,
// with the exact solution (and the exact multiplier for the L2 couplings); see
// Arlequin::PrintResults.
//------------------------------------------------------------------------------

#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include "Arlequin.h"
#include "CompMesh.h"
#include "GeoMesh.h"
#include "GeoMeshTools.h"
#include "L2Projection.h"
#include "LinearAnalysis.h"
#include "Poisson.h"

namespace {

// Exact solution and source term
void Exact(const VecDouble &x, VecDouble &u, MatrixDouble &du){
    u[0] = std::sin(M_PI * x[0]) + x[0];
    du(0,0) = M_PI * std::cos(M_PI * x[0]) + 1.;
}
void Force(const VecDouble &x, VecDouble &f){
    f[0] = M_PI * M_PI * std::sin(M_PI * x[0]);
}

// Problem data
const REAL kPatchStart = 0.3, kPatchEnd = 0.7;  // local model
const REAL kGlueThickness = 0.1;                 // gluing zones at both ends of the patch
const REAL kEpsilon = 1.e-3;

// Coefficient of the stabilization parameter tau = c h^2 (optional 5th argument)
REAL gStabCoef = 1.;
// Residual of the stabilization (optional 6th argument)
ArlequinResidual gStabResidual = ArlequinResidual::kLocal;
// Power q of h in tau = c h^q of the residual gradient stabilization (optional 7th argument)
int gGradTauPower = 4;
// Space of the Lagrange multipliers: local or global model (optional 8th argument)
ArlequinMultiplierSpace gMultiplierSpace = ArlequinMultiplierSpace::kLocal;
const std::string kResultDir = "results_arlequin1D";

// Material ids
const int kVolume = 1, kLeft = 2, kRight = 3;

/// Computational mesh of the Poisson problem. The global model has the Dirichlet conditions at
/// the ends of the domain; the local model has no boundary condition (it is glued to the global one)
CompMesh *CreateCompMesh(GeoMesh *gmesh, int order, bool hierarchical, bool global){
    CompMesh *cmesh = new CompMesh(gmesh, hierarchical ? ApproxType::EHierarquic : ApproxType::EIsoparametric);
    cmesh->Dimension() = 1;
    cmesh->SetDefaultOrder(order);
    Poisson *mat = new Poisson(kVolume, 1);
    mat->SetForcingFunction(Force);
    mat->SetExactSolution(Exact);
    cmesh->InsertMaterial(mat);
    if (global){
        MatrixDouble val1(1,1);
        val1.setZero();
        VecDouble val2(1);
        val2[0] = 0.;
        cmesh->InsertMaterial(new L2Projection(kLeft, 0, BoundaryConditionType::kDirichlet, val1, val2));
        val2[0] = 1.;
        cmesh->InsertMaterial(new L2Projection(kRight, 0, BoundaryConditionType::kDirichlet, val1, val2));
    }
    cmesh->AutoBuild();
    return cmesh;
}

enum class MeshType {kCoincident, kNested, kNonMatching};
enum class CouplingType {kL2, kH1, kL2Stab, kH1Stab, kL2Grad, kH1Grad};
const std::vector<CouplingType> kAllCouplings = {CouplingType::kL2, CouplingType::kH1, CouplingType::kL2Stab,
                                                 CouplingType::kH1Stab, CouplingType::kL2Grad, CouplingType::kH1Grad};

bool IsH1(CouplingType c){
    return c == CouplingType::kH1 || c == CouplingType::kH1Stab || c == CouplingType::kH1Grad;
}
ArlequinStabilization Stabilization(CouplingType c){
    if (c == CouplingType::kL2Stab || c == CouplingType::kH1Stab) return ArlequinStabilization::kGLS;
    if (c == CouplingType::kL2Grad || c == CouplingType::kH1Grad) return ArlequinStabilization::kResidualGradient;
    return ArlequinStabilization::kNone;
}
std::string Name(ArlequinResidual r){
    return r == ArlequinResidual::kLocal ? "local" : (r == ArlequinResidual::kGlobal ? "global" : "both");
}

std::string Name(MeshType m){
    return m == MeshType::kCoincident ? "coincident" : (m == MeshType::kNested ? "nested" : "nonmatching");
}
std::string Name(CouplingType c){
    switch (c){
        case CouplingType::kL2: return "L2";
        case CouplingType::kH1: return "H1";
        case CouplingType::kL2Stab: return "L2stab";
        case CouplingType::kH1Stab: return "H1stab";
        case CouplingType::kL2Grad: return "L2grad";
        case CouplingType::kH1Grad: return "H1grad";
    }
    return "";
}

/// Numbers of global and local elements of the refinement level
void MeshSizes(MeshType type, int level, int &nGlobal, int &nLocal){
    const int r = 1 << level;
    const REAL patch = kPatchEnd - kPatchStart;
    switch (type){
        case MeshType::kCoincident:   // global h = 0.1/r, local elements = global elements of the patch
            nGlobal = 10 * r;
            nLocal = static_cast<int>(std::lround(patch * nGlobal));
            break;
        case MeshType::kNested:       // local h = global h / 2
            nGlobal = 10 * r;
            nLocal = static_cast<int>(std::lround(2. * patch * nGlobal));
            break;
        case MeshType::kNonMatching:  // global h = 1/(7r): patch ends inside global elements
            nGlobal = 7 * r;
            nLocal = 8 * r;           // local h = 0.05/r (2 elements in the gluing zone at level 0)
            break;
    }
}

struct Result {
    REAL h;
    VecDouble errors;   // see Arlequin::ComputeError
    REAL lambdaError;
};

/// Solves a case. The messages of the meshes and of the analysis are printed only if verbose; the
/// results are written with the prefix resultPrefix if it is not empty
Result Solve(int order, bool hierarchical, MeshType meshType, CouplingType coupling, int level, bool verbose,
             const std::string &resultPrefix){
    std::streambuf *coutBuf = std::cout.rdbuf();
    if (!verbose) std::cout.rdbuf(nullptr);
    int nGlobal, nLocal;
    MeshSizes(meshType, level, nGlobal, nLocal);
    const int geoOrder = hierarchical ? 1 : order;
    GeoMesh *gGlobal = GeoMeshTools::CreateUniformLine(0., 1., nGlobal, geoOrder, kVolume, kLeft, kRight);
    GeoMesh *gLocal = GeoMeshTools::CreateUniformLine(kPatchStart, kPatchEnd, nLocal, geoOrder, kVolume, -1, -1);
    CompMesh *global = CreateCompMesh(gGlobal, order, hierarchical, true);
    CompMesh *local = CreateCompMesh(gLocal, order, hierarchical, false);

    // coupling operator C(mu, v) = int (k0 mu v + k1 mu' v'), k1 = l^2 for the H1 coupling
    const bool h1 = IsH1(coupling);
    std::vector<CompMesh *> meshes = {global, local};
    Arlequin arl(meshes, 1., h1 ? kGlueThickness * kGlueThickness : 0.);
    arl.SetGlueZoneThickness(kGlueThickness);
    arl.SetEpsilon(kEpsilon);
    arl.SetWeightType(ArlequinWeightType::kLinear);
    arl.SetStabilization(Stabilization(coupling), gStabCoef, gStabResidual);
    arl.SetResidualGradientPower(gGradTauPower);
    arl.SetMultiplierSpace(gMultiplierSpace);
    arl.SetUp();

    // full system (the reduced solver needs invertible blocks of both models, and the local model
    // has no boundary condition)
    LinearAnalysis an(&arl, SolverType::ELU, false);
    an.Run();
    std::cout.rdbuf(coutBuf);

    Result res;
    res.h = 1. / nGlobal;
    res.errors = arl.ComputeError(Exact);
    // exact multiplier of the L2 coupling: k0 lambda = -(alpha_1 u')' - alpha_1 f = -alpha_1' u'
    auto lambdaExact = [&arl](const VecDouble &x){
        VecDouble u(3);
        MatrixDouble du(3,3);
        Exact(x, u, du);
        return -arl.LocalWeightGradient(x)[0] * du(0,0);
    };
    res.lambdaError = arl.MultiplierError(lambdaExact);
    if (!resultPrefix.empty()){
        // the exact multiplier is known for the L2 couplings only
        const bool l2 = !h1;
        arl.PrintResults(resultPrefix, Exact, l2 ? std::function<REAL(const VecDouble &)>(lambdaExact) : nullptr, 20);
    }
    return res;
}

void RunStudy(int order, bool hierarchical, MeshType meshType, CouplingType coupling, int nlevels, bool printLast){
    std::cout << "\nOrder " << order << (hierarchical ? " hierarchical" : " isoparametric")
              << ", " << Name(meshType) << " meshes, " << Name(coupling) << " coupling";
    if (Stabilization(coupling) != ArlequinStabilization::kNone) std::cout << " (" << Name(gStabResidual) << " residual)";
    if (gMultiplierSpace == ArlequinMultiplierSpace::kGlobal) std::cout << ", multipliers of the global model";
    std::cout << "\n";
    std::cout << std::setw(10) << "h_global" << std::setw(12) << "u L2" << std::setw(7) << "rate"
              << std::setw(12) << "u H1" << std::setw(7) << "rate" << std::setw(12) << "gap L2"
              << std::setw(12) << "lambda L2" << "\n";
    std::vector<Result> res;
    for (int level = 0; level < nlevels; level++){
        const bool finest = level == nlevels - 1;
        const std::string prefix = finest ? kResultDir + "/p" + std::to_string(order) + (hierarchical ? "_hier_" : "_iso_")
                                            + Name(meshType) + "_" + Name(coupling)
                                            + (Stabilization(coupling) != ArlequinStabilization::kNone ? "_" + Name(gStabResidual) : "")
                                            + (gMultiplierSpace == ArlequinMultiplierSpace::kGlobal ? "_globalmult" : "") : "";
        res.push_back(Solve(order, hierarchical, meshType, coupling, level, printLast && finest, prefix));
        const Result &r = res.back();
        std::cout << std::scientific << std::setprecision(3) << std::setw(10) << r.h
                  << std::setw(12) << r.errors[0];
        if (level > 0) std::cout << std::fixed << std::setprecision(2) << std::setw(7)
                                 << std::log(res[level-1].errors[0] / r.errors[0]) / std::log(res[level-1].h / r.h);
        else std::cout << std::setw(7) << "-";
        std::cout << std::scientific << std::setprecision(3) << std::setw(12) << r.errors[1];
        if (level > 0) std::cout << std::fixed << std::setprecision(2) << std::setw(7)
                                 << std::log(res[level-1].errors[1] / r.errors[1]) / std::log(res[level-1].h / r.h);
        else std::cout << std::setw(7) << "-";
        std::cout << std::scientific << std::setprecision(3) << std::setw(12) << r.errors[6];
        // the exact multiplier is known for the L2 coupling only
        const bool l2 = !IsH1(coupling);
        if (l2) std::cout << std::setw(12) << r.lambdaError << "\n";
        else std::cout << std::setw(12) << "-" << "\n";
    }
    std::cout << std::defaultfloat;
}

} // namespace

int main(int argc, char **argv){
    std::vector<int> orders = {1, 2, 3};
    std::vector<bool> approxs = {false, true};
    std::vector<MeshType> meshTypes = {MeshType::kCoincident, MeshType::kNested, MeshType::kNonMatching};
    std::vector<CouplingType> couplings = kAllCouplings;
    if (argc > 1) orders = {std::stoi(argv[1])};
    if (argc > 2) approxs = {std::string(argv[2]) == "hier"};
    if (argc > 3){
        const std::string m = argv[3];
        meshTypes = {m == "coincident" ? MeshType::kCoincident : (m == "nested" ? MeshType::kNested : MeshType::kNonMatching)};
    }
    if (argc > 4){
        const std::string c = argv[4];
        couplings.clear();
        for (CouplingType ct : kAllCouplings) if (Name(ct) == c) couplings = {ct};
        if (couplings.empty()){
            std::cout << "unknown coupling " << c << "\n";
            return 1;
        }
    }

    if (argc > 5) gStabCoef = std::stod(argv[5]);
    if (argc > 6){
        const std::string r = argv[6];
        gStabResidual = r == "global" ? ArlequinResidual::kGlobal : (r == "both" ? ArlequinResidual::kBoth : ArlequinResidual::kLocal);
    }
    if (argc > 7) gGradTauPower = std::stoi(argv[7]);
    if (argc > 8) gMultiplierSpace = std::string(argv[8]) == "global" ? ArlequinMultiplierSpace::kGlobal : ArlequinMultiplierSpace::kLocal;

    const int nlevels = 5;
    std::filesystem::create_directories(kResultDir);
    for (int order : orders){
        for (bool hier : approxs){
            if (!hier && order > 3) continue;   // isoparametric lines up to cubic
            for (MeshType m : meshTypes){
                for (CouplingType c : couplings){
                    const bool last = order == orders.back() && hier == approxs.back() && m == meshTypes.back() && c == couplings.back();
                    RunStudy(order, hier, m, c, nlevels, last);
                }
            }
        }
    }
    return 0;
}
