#include <NonLinearAnalysis.h>
#include <MixedNavierStokes.h>
#include <NavierStokes.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "StokesTestTools.h"
#include "StokesExactSolution.h"

using namespace StokesTest;

// Convergence of the steady Navier-Stokes problem on the unit square/cube
//     rho (u.grad) u - mu Laplacian(u) + grad p = f,   div u = 0,
// with the divergence free manufactured solution of StokesExactSolution.h (max |u| ~ pi in 2D and
// ~ 2 pi in 3D). The nonlinear problems are solved by the Newton-Raphson method
// (NonLinearAnalysis) from the zero initial solution.
//
// Boundary conditions (see StokesTestTools.h): u = 0 on the side x = 0 and the exact traction on
// the other sides.
//
// Two formulations are tested:
//   - MixedNavierStokes: stable mixed formulation with the lowest order Taylor-Hood elements
//     (P2/P1 and Q2/Q1). Expected rates: |u - u_h|_L2 ~ h^3, |u - u_h|_H1 ~ h^2 and
//     |p - p_h|_L2 = O(h^2) (checked as a lower bound for the rate). The tangent is exact: the
//     Newton-Raphson method converges quadratically (6 to 8 iterations).
//   - MixedNavierStokes + SUPG/LSIC (Taylor-Hood): same rates. The strong residual of SUPG includes
//     the viscous term (second derivatives of the shape functions), so SUPG is consistent; without
//     it (UseViscousResidual(false)) the velocity L2 rate drops to 2 (see CheckTaylorHoodSUPG).
//   - NavierStokes with equal order elements of order k = 2, 3 (hierarchical): the strong residual
//     includes the viscous term (second derivatives), and the rates are optimal (k+1, k, k).
//     Only 2D (the 3D cases are tested for the Stokes problem in testStokes).
//   - NavierStokes: SUPG/PSPG/LSIC stabilized formulation with equal order linear elements
//     (P1/P1, Q1/Q1). The rates depend on the definition of the stabilization parameters, so
//     they are only printed and the test checks that the errors decrease. The convergence of
//     the Newton-Raphson method is not quadratic, because the tangent neglects the derivatives
//     of the stabilization parameters.
//
// Reynolds numbers rho max|u| L / mu: 2D ~ 15 (Taylor-Hood, mu = 0.2) and ~ 6 (stabilized,
// mu = 0.5); 3D ~ 6 (mu = 1). The undamped Newton method from the zero solution diverges on the
// coarse meshes of the sequences for larger Reynolds numbers (the stabilized discrete problem
// is more nonlinear on coarse meshes).

const REAL kDensity = 1.;
/// Viscosities: the 3D velocity is twice as large (max |u| ~ 2 pi)
REAL ViscosityStable(int dim){ return dim == 2 ? 0.2 : 1.; }
REAL ViscosityStabilized(int dim){ return dim == 2 ? 0.5 : 1.; }

/// Exact solution of the problem with the viscosity mu
struct ExactSolution {
    StokesConvergence::StokesSolution<2> sol2D;
    StokesConvergence::StokesSolution<3> sol3D;
    explicit ExactSolution(REAL mu) : sol2D{mu, kDensity}, sol3D{mu, kDensity} {}

    /// Exact traction (the convective term adds no boundary term)
    TractionFunction Traction(int dim) const {
        if (dim == 2){
            auto s = sol2D;
            return [s](const VecDouble &x, const REAL *n, VecDouble &t){ s.Traction(x, n, t); };
        }
        auto s = sol3D;
        return [s](const VecDouble &x, const REAL *n, VecDouble &t){ s.Traction(x, n, t); };
    }

    void Set(WeakForm *mat, int dim) const {
        if (dim == 2){
            auto s = sol2D;
            mat->SetForcingFunction([s](const VecDouble &x, VecDouble &f){ s.Force(x, f); });
            mat->SetExactSolution([s](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ s.Exact(x, u, gradU); });
        } else {
            auto s = sol3D;
            mat->SetForcingFunction([s](const VecDouble &x, VecDouble &f){ s.Force(x, f); });
            mat->SetExactSolution([s](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ s.Exact(x, u, gradU); });
        }
    }
};

// Newton-Raphson parameters: tolerance on the norm of the solution increment and maximum number
// of iterations 
const REAL kNewtonTolerance = 1.e-9;
const int kNewtonMaxIterations = 15;

/// Formulations: Taylor-Hood (MixedNavierStokes) without and with SUPG/LSIC, and equal order
/// SUPG/PSPG/LSIC (NavierStokes)
enum class Formulation {TaylorHood, TaylorHoodSUPG, EqualOrder};

/// Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
/// (equal order elements of the given order)
VecDouble SolveNavierStokes(GeoMesh *gmesh, const StokesProblem &pb, Formulation form, int order = 1){
    CompMesh *cmesh = nullptr;
    if (form == Formulation::EqualOrder){
        const ExactSolution exact(ViscosityStabilized(pb.dim));
        NavierStokes *mat = new NavierStokes(pb.domainId, pb.dim, kDensity, ViscosityStabilized(pb.dim));
        exact.Set(mat, pb.dim);
        cmesh = CreateEqualOrderMesh(gmesh, pb, mat, exact.Traction(pb.dim), order);
    } else {
        const ExactSolution exact(ViscosityStable(pb.dim));
        MixedNavierStokes *mat = new MixedNavierStokes(pb.domainId, pb.dim, kDensity, ViscosityStable(pb.dim));
        if (form == Formulation::TaylorHoodSUPG){
            mat->EnableSUPG();
            mat->EnableLSIC();
        }
        exact.Set(mat, pb.dim);
        cmesh = CreateTaylorHoodMesh(gmesh, pb, mat, exact.Traction(pb.dim));
    }

    // the tangent matrices are not symmetric
    NonLinearAnalysis an(cmesh, SolverType::ELU, kNewtonTolerance, kNewtonMaxIterations);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    std::vector<std::string> ScalarNames = {"Pressure","ExactPressure"};
    std::vector<std::string> VectorNames = {"Velocity","ExactVelocity"};
    VTUGenerator::PrintResults(cmesh,"resNavierStokes" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

/// Runs the refinement sequence and returns the errors of velocity (L2, H1) and pressure (L2)
void RunSequence(const StokesProblem &pb, bool tensor, Formulation form, const std::vector<int> &ndivs,
                 std::vector<double> &h, std::vector<double> &errU, std::vector<double> &errH1,
                 std::vector<double> &errP, int order = 1){
    for (int ndiv : ndivs){
        GeoMesh *gmesh = ReadMesh(pb, tensor, ndiv);
        VecDouble errors = SolveNavierStokes(gmesh, pb, form, order);
        h.push_back(1./ndiv);
        errU.push_back(errors[0]);
        errH1.push_back(errors[1]);
        errP.push_back(errors[2]);
    }
}

/// Taylor-Hood: checks the theoretical rates of u (L2 3, H1 2) and p (L2 2)
void CheckTaylorHood(const StokesProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, Formulation::TaylorHood, ndivs, h, errU, errH1, errP);

    const std::string label = "Navier-Stokes " + std::to_string(pb.dim) + "D stable - Taylor-Hood " + ElementName(pb.dim, tensor, 2, 1);
    PoissonConvergence::CheckRates(label + " (velocity)", 2, h, errU, errH1);
    PrintPressure(h, errP);
    INFO(label << " (pressure)");
    CHECK(PoissonConvergence::Rates(h, errP).back() >= 2. - 0.25);
}

/// Taylor-Hood + SUPG/LSIC: checks the theoretical rates u L2 3, u H1 2 and p L2 >= 2 (with the
/// usual margin of 0.25). They depend on the viscous term -mu div(grad u + grad u^T) in the strong
/// residual of SUPG (computed with the second derivatives of the shape functions): without it SUPG
/// is inconsistent for the quadratic velocity and the velocity L2 rate drops to 2 (2D, 64
/// divisions: u L2 1.5e-4 instead of 1.8e-5, p L2 7.9e-4 instead of 1.0e-4).
void CheckTaylorHoodSUPG(const StokesProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, Formulation::TaylorHoodSUPG, ndivs, h, errU, errH1, errP);

    const std::string label = "Navier-Stokes " + std::to_string(pb.dim) + "D stable - Taylor-Hood " + ElementName(pb.dim, tensor, 2, 1) + " + SUPG/LSIC";
    PrintTable(label + " (optimal: 3, 2, 2)", h, errU, errH1, errP);

    INFO(label);
    CHECK(PoissonConvergence::Rates(h, errH1).back() == Approx(2.).margin(0.25));
    CHECK(PoissonConvergence::Rates(h, errU).back() == Approx(3.).margin(0.25));
    CHECK(PoissonConvergence::Rates(h, errP).back() >= 2. - 0.25);
}

/// SUPG/PSPG/LSIC stabilized: prints the rates and checks that every error decreases
void CheckStabilized(const StokesProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, Formulation::EqualOrder, ndivs, h, errU, errH1, errP);

    const std::string label = "Navier-Stokes " + std::to_string(pb.dim) + "D stabilized (SUPG/PSPG/LSIC) - " + ElementName(pb.dim, tensor, 1, 1);
    PrintTable(label + " (optimal: 2, 1, 1-1.5)", h, errU, errH1, errP);

    INFO(label);
    for (size_t i = 1; i < h.size(); i++){
        INFO("h = " << h[i]);
        CHECK(errU[i] < errU[i-1]);
        CHECK(errH1[i] < errH1[i-1]);
        CHECK(errP[i] < errP[i-1]);
    }
}

/// SUPG/PSPG/LSIC stabilized with equal order elements of order k >= 2 (hierarchical shape
/// functions): checks the optimal rates of u (L2 k+1, H1 k) and p (L2 >= k), obtained with the
/// viscous term in the strong residual (second derivatives of the shape functions)
void CheckStabilizedHighOrder(const StokesProblem &pb, bool tensor, int order, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, Formulation::EqualOrder, ndivs, h, errU, errH1, errP, order);

    const std::string label = "Navier-Stokes " + std::to_string(pb.dim) + "D stabilized (SUPG/PSPG/LSIC) - " + ElementName(pb.dim, tensor, order, order);
    PoissonConvergence::CheckRates(label + " (velocity)", order, h, errU, errH1);
    PrintPressure(h, errP);
    INFO(label << " (pressure)");
    CHECK(PoissonConvergence::Rates(h, errP).back() >= order - 0.25);
}

TEST_CASE("NavierStokes_2D_Stable_TaylorHood","[NavierStokes][stable][2D]")
{
    SECTION("Triangles P2/P1"){
        CheckTaylorHood(kProblem2D, false, {4, 8, 16, 32});
    }
    SECTION("Quadrilaterals Q2/Q1"){
        CheckTaylorHood(kProblem2D, true, {4, 8, 16, 32});
    }
}

TEST_CASE("NavierStokes_3D_Stable_TaylorHood","[NavierStokes][stable][3D]")
{
    SECTION("Tetrahedra P2/P1"){
        CheckTaylorHood(kProblem3D, false, {2, 4, 8});
    }
    SECTION("Hexahedra Q2/Q1"){
        CheckTaylorHood(kProblem3D, true, {2, 4, 8});
    }
}

TEST_CASE("NavierStokes_2D_Stable_TaylorHood_SUPG_LSIC","[NavierStokes][stable][SUPG][2D]")
{
    SECTION("Triangles P2/P1"){
        CheckTaylorHoodSUPG(kProblem2D, false, {16, 32, 64});
    }
    SECTION("Quadrilaterals Q2/Q1"){
        CheckTaylorHoodSUPG(kProblem2D, true, {16, 32, 64});
    }
}

TEST_CASE("NavierStokes_3D_Stable_TaylorHood_SUPG_LSIC","[NavierStokes][stable][SUPG][3D]")
{
    SECTION("Tetrahedra P2/P1"){
        CheckTaylorHoodSUPG(kProblem3D, false, {2, 4, 8});
    }
    SECTION("Hexahedra Q2/Q1"){
        CheckTaylorHoodSUPG(kProblem3D, true, {2, 4, 8});
    }
}

TEST_CASE("NavierStokes_2D_Stabilized","[NavierStokes][stabilized][2D]")
{
    SECTION("Triangles P1/P1"){
        CheckStabilized(kProblem2D, false, {4, 8, 16, 32});
    }
    SECTION("Quadrilaterals Q1/Q1"){
        CheckStabilized(kProblem2D, true, {4, 8, 16, 32});
    }
}

TEST_CASE("NavierStokes_3D_Stabilized","[NavierStokes][stabilized][3D]")
{
    SECTION("Tetrahedra P1/P1"){
        CheckStabilized(kProblem3D, false, {4, 8, 16});
    }
    SECTION("Hexahedra Q1/Q1"){
        CheckStabilized(kProblem3D, true, {4, 8, 16});
    }
}

TEST_CASE("NavierStokes_2D_Stabilized_HighOrder","[NavierStokes][stabilized][highorder][2D]")
{
    for (int order : {2, 3}){
        SECTION("Triangles P" + std::to_string(order)){
            CheckStabilizedHighOrder(kProblem2D, false, order, {8, 16, 32});
        }
        SECTION("Quadrilaterals Q" + std::to_string(order)){
            CheckStabilizedHighOrder(kProblem2D, true, order, {8, 16, 32});
        }
    }
}

