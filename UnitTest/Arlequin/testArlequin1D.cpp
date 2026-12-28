#include <cmath>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <catch2/catch.hpp>
#include "Arlequin.h"
#include "CompMesh.h"
#include "GeoMesh.h"
#include "GeoMeshTools.h"
#include "L2Projection.h"
#include "LinearAnalysis.h"
#include "Poisson.h"

// Arlequin method with two overlapping 1D meshes, Poisson problem (see examples/Arlequin1D.cpp):
//     -u'' = f in (0,1), u(0) = 0, u(1) = 1, u = sin(pi x) + x,
// global model on (0,1), local model on (0.3,0.7), gluing zones of thickness 0.1 at both ends of
// the patch, linear weight functions. Checks the optimal rates of the Arlequin solution (u_0 outside
// the patch, u_1 in it), L2 p+1 and H1 p, for elements of order 1 to 3, isoparametric and
// hierarchical, with coincident and non-matching meshes, and the L2, H1 and stabilized L2
// couplings. With the L2 coupling and coincident meshes the gluing constraint is exact (u_0 = u_1
// in the gluing zone). The stabilizations (GLS: tau int L(mu) r; gradient of the residual:
// tau int grad(mu) . grad(r)) are checked with the residual of the local model, of the global model
// and their average, with linear weights (with constant weights grad(alpha_1) = 0 in the gluing
// zone and the three residuals coincide).
//
// The results of the finest mesh of every case are written to
// results_testArlequin1D/<case>_{global,local,multiplier}0.vtu and <case>.dat, with
// <case> = p<order>_<iso|hier>_<coincident|nonmatching>_<coupling>[_<residual>][_linear]: u_0, u_1
// and the Lagrange multiplier, with the exact solution (and the exact multiplier
// lambda = -alpha_1' u' for the L2 couplings); see Arlequin::PrintResults.

namespace {

void Exact(const VecDouble &x, VecDouble &u, MatrixDouble &du){
    u[0] = std::sin(M_PI * x[0]) + x[0];
    du(0,0) = M_PI * std::cos(M_PI * x[0]) + 1.;
}
void Force(const VecDouble &x, VecDouble &f){
    f[0] = M_PI * M_PI * std::sin(M_PI * x[0]);
}

const REAL kPatchStart = 0.3, kPatchEnd = 0.7, kGlueThickness = 0.1;
const int kVolume = 1, kLeft = 2, kRight = 3;

/// Coupling operator, stabilization of the multipliers, residual of the stabilization and weights
struct Coupling {
    bool h1 = false;    // H1 coupling (k1 = l^2), otherwise L2
    ArlequinStabilization stab = ArlequinStabilization::kNone;
    ArlequinResidual residual = ArlequinResidual::kLocal;
    ArlequinWeightType weight = ArlequinWeightType::kLinear;

    std::string Name() const {
        std::string n = h1 ? "H1" : "L2";
        if (stab == ArlequinStabilization::kGLS) n += "stab";
        if (stab == ArlequinStabilization::kResidualGradient) n += "grad";
        if (stab != ArlequinStabilization::kNone)
            n += residual == ArlequinResidual::kLocal ? "_local" : (residual == ArlequinResidual::kGlobal ? "_global" : "_both");
        if (weight == ArlequinWeightType::kLinear) n += "_linear";
        return n;
    }
};

const Coupling kL2{false}, kH1{true}, kL2Stab{false, ArlequinStabilization::kGLS};

const std::string kResultDir = "results_testArlequin1D";

std::string CaseName(int order, bool hierarchical, bool matching, const Coupling &coupling){
    return "p" + std::to_string(order) + (hierarchical ? "_hier" : "_iso") + (matching ? "_coincident" : "_nonmatching")
         + "_" + coupling.Name();
}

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

/// Errors of Arlequin::ComputeError for the refinement level (global h = 0.1/2^level for coincident
/// meshes, 1/(7 2^level) for non-matching ones). The results are written with the prefix
/// resultPrefix if it is not empty
VecDouble Solve(int order, bool hierarchical, bool matching, const Coupling &coupling, int level, REAL &h,
                const std::string &resultPrefix = ""){
    const int r = 1 << level;
    const int nGlobal = matching ? 10 * r : 7 * r;
    const int nLocal = matching ? 4 * r : 8 * r;
    h = 1. / nGlobal;
    const int geoOrder = hierarchical ? 1 : order;
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    CompMesh *global = CreateCompMesh(GeoMeshTools::CreateUniformLine(0., 1., nGlobal, geoOrder, kVolume, kLeft, kRight), order, hierarchical, true);
    CompMesh *local = CreateCompMesh(GeoMeshTools::CreateUniformLine(kPatchStart, kPatchEnd, nLocal, geoOrder, kVolume, -1, -1), order, hierarchical, false);
    std::vector<CompMesh *> meshes = {global, local};
    Arlequin arl(meshes, 1., coupling.h1 ? kGlueThickness * kGlueThickness : 0.);
    arl.SetGlueZoneThickness(kGlueThickness);
    arl.SetEpsilon(1.e-3);
    arl.SetWeightType(coupling.weight);
    arl.SetStabilization(coupling.stab, 1., coupling.residual);
    arl.SetUp();
    LinearAnalysis an(&arl, SolverType::ELU, false);
    an.Run();
    std::cout.rdbuf(coutBuf);
    if (!resultPrefix.empty()){
        // exact multiplier of the L2 couplings: k0 lambda = -alpha_1' u'
        std::function<REAL(const VecDouble &)> lambdaExact = nullptr;
        if (!coupling.h1){
            lambdaExact = [&arl](const VecDouble &x){
                VecDouble u(3);
                MatrixDouble du(3,3);
                Exact(x, u, du);
                return -arl.LocalWeightGradient(x)[0] * du(0,0);
            };
        }
        std::filesystem::create_directories(kResultDir);
        arl.PrintResults(kResultDir + "/" + resultPrefix, Exact, lambdaExact, 20);
    }
    return arl.ComputeError(Exact);
}

void CheckRates(int order, bool hierarchical, bool matching, const Coupling &coupling){
    const std::string name = std::string("order ") + std::to_string(order) + (hierarchical ? " hierarchical" : " isoparametric")
                           + (matching ? ", coincident" : ", non-matching") + " meshes, " + coupling.Name() + " coupling";
    const int nlevels = 4;
    std::vector<REAL> h(nlevels);
    std::vector<VecDouble> err(nlevels);
    for (int level = 0; level < nlevels; level++){
        const std::string prefix = level == nlevels - 1 ? CaseName(order, hierarchical, matching, coupling) : "";
        err[level] = Solve(order, hierarchical, matching, coupling, level, h[level], prefix);
    }
    const REAL rL2 = std::log(err[nlevels-2][0] / err[nlevels-1][0]) / std::log(h[nlevels-2] / h[nlevels-1]);
    const REAL rH1 = std::log(err[nlevels-2][1] / err[nlevels-1][1]) / std::log(h[nlevels-2] / h[nlevels-1]);
    std::cout << std::left << std::setw(80) << name << std::right << std::scientific << std::setprecision(3)
              << " u L2 " << err.back()[0] << " (" << std::fixed << std::setprecision(2) << rL2 << ")"
              << std::scientific << std::setprecision(3) << "  u H1 " << err.back()[1] << " (" << std::fixed
              << std::setprecision(2) << rH1 << ")" << std::scientific << std::setprecision(3)
              << "  gap " << err.back()[6] << std::defaultfloat << "\n";
    INFO(name);
    // optimal rates (the rates of the coarse meshes may be above them)
    CHECK(rL2 > order + 1. - 0.25);
    CHECK(rH1 > order - 0.25);
    // the L2 coupling with coincident meshes imposes u_0 = u_1 in the gluing zone
    if (matching && !coupling.h1 && coupling.stab == ArlequinStabilization::kNone) CHECK(err.back()[6] < 1.e-10);
}

} // namespace

TEST_CASE("Arlequin1D_Poisson_Isoparametric","[Arlequin][1D]")
{
    for (int order : {1, 2, 3}){
        for (bool matching : {true, false}){
            for (const Coupling &c : {kL2, kH1, kL2Stab}) CheckRates(order, false, matching, c);
        }
    }
}

TEST_CASE("Arlequin1D_Poisson_Hierarchical","[Arlequin][1D]")
{
    for (int order : {1, 2, 3, 4}){
        for (bool matching : {true, false}){
            for (const Coupling &c : {kL2, kH1, kL2Stab}) CheckRates(order, true, matching, c);
        }
    }
}

TEST_CASE("Arlequin1D_Poisson_Stabilizations","[Arlequin][1D]")
{
    // GLS and gradient of the residual, L2 and H1 couplings, residual of the local model, of the
    // global model and their average, linear weights
    for (int order : {1, 2, 3}){
        for (bool hierarchical : {false, true}){
            for (bool matching : {true, false}){
                for (ArlequinStabilization stab : {ArlequinStabilization::kGLS, ArlequinStabilization::kResidualGradient}){
                    for (bool h1 : {false, true}){
                        for (ArlequinResidual res : {ArlequinResidual::kLocal, ArlequinResidual::kGlobal, ArlequinResidual::kBoth}){
                            CheckRates(order, hierarchical, matching, Coupling{h1, stab, res, ArlequinWeightType::kLinear});
                        }
                    }
                }
            }
        }
    }
}
