#ifndef ARLEQUINTESTTOOLS_H
#define ARLEQUINTESTTOOLS_H

// Arlequin method with two overlapping meshes in 2D and 3D, Poisson problem:
//     -Laplacian(u) = f in (0,1)^dim, u = 0 on the boundary, u = prod_d sin(pi x_d),
// global model on (0,1)^dim, local model on the patch (0.2,0.8)^dim, gluing zone of thickness 0.2
// along the boundary of the patch, smooth weights (product of C1 ramps of the distances to the faces
// of the patch, Arlequin kSmooth; the P1/Q1 interpolation of the ramp, kLinear, makes the exact
// multiplier discontinuous across the elements, which spoils the residual gradient stabilization
// and the high order rates with non-matching meshes). Meshes:
//  - coincident: global h = 0.2/2^l, local elements = global elements of the patch;
//  - non-matching: global h = 0.25/2^l (the boundary of the patch cuts the global elements), local
//    h = 0.15/2^l;
//  - nested: global h = 0.2/2^l, local h = global h / 2 (the gluing zone is made of global elements).
// The Lagrange multipliers are in the space of the local model or of the global one.
// The convergence rates of the Arlequin solution (u_0 outside the patch, u_1 in it) are checked.
// Results of the finest mesh of each case (Arlequin::PrintResults: u_0, u_1 and the multipliers,
// with the exact solution and, for the L2 couplings, the exact multiplier) in
// results_testArlequin2D/ or results_testArlequin3D/: <case>_global0.vtu, <case>_local0.vtu and
// <case>_multiplier0.vtu.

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

namespace ArlequinTest {

inline int gDim = 2;

inline void Exact(const VecDouble &x, VecDouble &u, MatrixDouble &du){
    REAL s[3], c[3];
    for (int d = 0; d < 3; d++){
        s[d] = d < gDim ? std::sin(M_PI * x[d]) : 1.;
        c[d] = d < gDim ? M_PI * std::cos(M_PI * x[d]) : 0.;
    }
    u[0] = s[0] * s[1] * s[2];
    du.setZero();
    du(0,0) = c[0] * s[1] * s[2];
    du(1,0) = s[0] * c[1] * s[2];
    du(2,0) = s[0] * s[1] * c[2];
}

inline void Force(const VecDouble &x, VecDouble &f){
    VecDouble u(3);
    MatrixDouble du(3,3);
    Exact(x, u, du);
    f[0] = gDim * M_PI * M_PI * u[0];
}

const REAL kPatchStart = 0.2, kPatchEnd = 0.8, kGlueThickness = 0.2;
const int kVolume = 1, kBoundary = 2;
/// Directory of the results of the 2D or 3D test (in the directory where the test runs)
inline std::string ResultDir(int dim){ return "results_testArlequin" + std::to_string(dim) + "D"; }

/// Coupling operator, stabilization of the multipliers and residual of the stabilization
struct Coupling {
    bool h1 = false;    // H1 coupling (k1 = l^2), otherwise L2
    ArlequinStabilization stab = ArlequinStabilization::kNone;
    ArlequinResidual residual = ArlequinResidual::kLocal;

    std::string Name() const {
        std::string n = h1 ? "H1" : "L2";
        if (stab == ArlequinStabilization::kGLS) n += "stab";
        if (stab == ArlequinStabilization::kResidualGradient) n += "grad";
        if (stab != ArlequinStabilization::kNone)
            n += residual == ArlequinResidual::kLocal ? "_local" : (residual == ArlequinResidual::kGlobal ? "_global" : "_both");
        return n;
    }
};

/// A case of the convergence study
struct Case {
    int dim = 2;
    bool simplex = false;       // triangles/tetrahedra, otherwise quadrilaterals/hexahedra
    int order = 1;
    bool hierarchical = true;
    bool matching = true;
    Coupling coupling;
    ArlequinWeightType weight = ArlequinWeightType::kSmooth;
    ArlequinMultiplierSpace multiplier = ArlequinMultiplierSpace::kLocal;
    bool nested = false;        // nested meshes (instead of coincident or non-matching)

    std::string Name() const {
        const char *el = dim == 2 ? (simplex ? "tri" : "quad") : (simplex ? "tet" : "hex");
        return std::string(el) + "_p" + std::to_string(order) + (hierarchical ? "_hier" : "_iso")
             + (nested ? "_nested" : (matching ? "_coincident" : "_nonmatching")) + "_" + coupling.Name()
             + (weight == ArlequinWeightType::kLinear ? "_linearweight" : "")
             + (multiplier == ArlequinMultiplierSpace::kGlobal ? "_globalmultipliers" : "");
    }
};

inline GeoMesh *CreateGeoMesh(const Case &c, REAL a, REAL b, int n, int matBoundary){
    GeoMesh *gmesh;
    if (c.dim == 2){
        gmesh = GeoMeshTools::CreateUniformRectangle(a, a, b, b, n, n, c.simplex, kVolume, matBoundary);
    } else {
        const double lo[3] = {a, a, a}, hi[3] = {b, b, b};
        const int nn[3] = {n, n, n};
        gmesh = GeoMeshTools::CreateUniformBox(lo, hi, nn, c.simplex, kVolume, matBoundary);
    }
    // isoparametric elements: the geometric order of the elements
    if (!c.hierarchical && c.order > 1){
        GeoMesh *high = GeoMeshTools::ElevateOrder(gmesh, c.order);
        delete gmesh;
        gmesh = high;
    }
    return gmesh;
}

inline CompMesh *CreateCompMesh(GeoMesh *gmesh, const Case &c, bool global){
    CompMesh *cmesh = new CompMesh(gmesh, c.hierarchical ? ApproxType::EHierarquic : ApproxType::EIsoparametric);
    cmesh->Dimension() = c.dim;
    cmesh->SetDefaultOrder(c.order);
    Poisson *mat = new Poisson(kVolume, c.dim);
    mat->SetForcingFunction(Force);
    mat->SetExactSolution(Exact);
    cmesh->InsertMaterial(mat);
    if (global){
        MatrixDouble val1(1,1);
        val1.setZero();
        VecDouble val2(1);
        val2[0] = 0.;
        cmesh->InsertMaterial(new L2Projection(kBoundary, c.dim - 1, BoundaryConditionType::kDirichlet, val1, val2));
    }
    cmesh->AutoBuild();
    return cmesh;
}

/// Errors of Arlequin::ComputeError at the refinement level; the results are written if print
inline VecDouble Solve(const Case &c, int level, REAL &h, bool print){
    gDim = c.dim;
    const int r = 1 << level;
    const int nGlobal = c.nested ? 5 * r : (c.matching ? 5 * r : 4 * r);
    const int nLocal = c.nested ? 6 * r : (c.matching ? 3 * r : 4 * r);
    h = 1. / nGlobal;
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    GeoMesh *gGlobal = CreateGeoMesh(c, 0., 1., nGlobal, kBoundary);
    GeoMesh *gLocal = CreateGeoMesh(c, kPatchStart, kPatchEnd, nLocal, -1);
    CompMesh *global = CreateCompMesh(gGlobal, c, true);
    CompMesh *local = CreateCompMesh(gLocal, c, false);
    std::vector<CompMesh *> meshes = {global, local};
    VecDouble errors;
    {
        Arlequin arl(meshes, 1., c.coupling.h1 ? kGlueThickness * kGlueThickness : 0.);
        arl.SetGlueZoneThickness(kGlueThickness);
        arl.SetEpsilon(1.e-3);
        arl.SetWeightType(c.weight);
        arl.SetMultiplierSpace(c.multiplier);
        arl.SetStabilization(c.coupling.stab, 1., c.coupling.residual);
        arl.SetUp();
        LinearAnalysis an(&arl, SolverType::ELU, false);
        an.Run();
        std::cout.rdbuf(coutBuf);
        errors = arl.ComputeError(Exact);
        if (print){
            // exact multiplier of the L2 couplings: k0 lambda = -grad(alpha_1) . grad(u)
            std::function<REAL(const VecDouble &)> lambdaExact = nullptr;
            if (!c.coupling.h1){
                lambdaExact = [&arl](const VecDouble &x){
                    VecDouble u(3);
                    MatrixDouble du(3,3);
                    Exact(x, u, du);
                    const VecDouble ga = arl.LocalWeightGradient(x);
                    return -(ga[0] * du(0,0) + ga[1] * du(1,0) + ga[2] * du(2,0));
                };
            }
            const std::string dir = ResultDir(c.dim);
            std::filesystem::create_directories(dir);
            std::cout.rdbuf(nullptr);
            arl.PrintResults(dir + "/" + c.Name(), Exact, lambdaExact);
            std::cout.rdbuf(coutBuf);
        }
    }
    delete global;
    delete local;
    delete gGlobal;
    delete gLocal;
    return errors;
}

/// Checks the rates of the last two levels: L2 >= order + 1 - tol, H1 >= order - tol
inline void CheckRates(const Case &c, int nlevels, REAL tol){
    std::vector<REAL> h(nlevels);
    std::vector<VecDouble> err(nlevels);
    for (int level = 0; level < nlevels; level++) err[level] = Solve(c, level, h[level], level == nlevels - 1);
    const REAL rL2 = std::log(err[nlevels-2][0] / err[nlevels-1][0]) / std::log(h[nlevels-2] / h[nlevels-1]);
    const REAL rH1 = std::log(err[nlevels-2][1] / err[nlevels-1][1]) / std::log(h[nlevels-2] / h[nlevels-1]);
    std::cout << std::left << std::setw(45) << c.Name() << std::right << std::scientific << std::setprecision(3)
              << " u L2 " << err.back()[0] << " (" << std::fixed << std::setprecision(2) << rL2 << ")"
              << std::scientific << std::setprecision(3) << "  u H1 " << err.back()[1] << " (" << std::fixed
              << std::setprecision(2) << rH1 << ")" << std::scientific << std::setprecision(3)
              << "  gap " << err.back()[6] << std::defaultfloat << std::endl;
    INFO(c.Name());
    CHECK(rL2 > c.order + 1. - tol);
    CHECK(rH1 > c.order - tol);
    // the L2 coupling with coincident meshes imposes u_0 = u_1 in the gluing zone
    if (c.matching && !c.nested && !c.coupling.h1 && c.coupling.stab == ArlequinStabilization::kNone) CHECK(err.back()[6] < 1.e-10);
}

} // namespace ArlequinTest

#endif
