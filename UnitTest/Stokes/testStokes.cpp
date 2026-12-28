#include <LinearAnalysis.h>
#include <MixedStokes.h>
#include <Stokes.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "StokesTestTools.h"
#include "StokesExactSolution.h"

using namespace StokesTest;

// Convergence of the Stokes problem on the unit square/cube
//     -mu Laplacian(u) + grad p = f,   div u = 0,   u = 0 on the boundary,
// with the divergence free manufactured solution of StokesExactSolution.h (mu = 1).
//
// Boundary conditions (see StokesTestTools.h): u = 0 on the side x = 0 and the exact traction on
// the other sides.
//
// Two formulations are tested:
//   - MixedStokes: stable mixed formulation with the lowest order Taylor-Hood elements
//     (velocity of order 2, continuous pressure of order 1: P2/P1 and Q2/Q1, hierarchical
//     shape functions on linear meshes). Expected rates:
//         |u - u_h|_L2 ~ h^3,  |u - u_h|_H1 ~ h^2,  |p - p_h|_L2 = O(h^2) (checked as a lower
//         bound for the rate: the pressure converges faster on the meshes used here).
//   - Stokes: PSPG stabilized formulation with equal order linear elements (P1/P1, Q1/Q1).
//     Optimal rates would be 2 (u, L2), 1 (u, H1) and 1 to 1.5 (p, L2), but they depend on
//     the definition of the stabilization parameter, so the rates are only printed and the
//     test checks that the errors decrease.
//   - Stokes with equal order elements of order k = 2, 3 (hierarchical shape functions on linear
//     meshes). The strong residual of PSPG includes the viscous term (second derivatives of the
//     shape functions), so the formulation is consistent and the rates are optimal:
//     k+1 (u, L2), k (u, H1) and k (p, L2, checked as a lower bound).

const REAL kViscosity = 1.;
const REAL kDensity = 1.;

const StokesConvergence::StokesSolution<2> kSolution2D = {kViscosity};
const StokesConvergence::StokesSolution<3> kSolution3D = {kViscosity};

/// Exact traction of the manufactured solution
const TractionFunction kTraction2D = [](const VecDouble &x, const REAL *n, VecDouble &t){ kSolution2D.Traction(x, n, t); };
const TractionFunction kTraction3D = [](const VecDouble &x, const REAL *n, VecDouble &t){ kSolution3D.Traction(x, n, t); };
const TractionFunction &Traction(int dim){ return dim == 2 ? kTraction2D : kTraction3D; }

void SetExactSolution(WeakForm *mat, int dim){
    if (dim == 2){
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution2D.Force(x, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution2D.Exact(x, u, gradU); });
    } else {
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution3D.Force(x, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution3D.Exact(x, u, gradU); });
    }
}

//------------------------------------------------------------------------------------------
// Stable formulation (MixedStokes) with Taylor-Hood elements
//------------------------------------------------------------------------------------------

/// Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
VecDouble SolveTaylorHood(GeoMesh *gmesh, const StokesProblem &pb){
    MixedStokes *mat = new MixedStokes(pb.domainId, pb.dim, kViscosity);
    SetExactSolution(mat, pb.dim);
    MixedCompMesh *cmesh = CreateTaylorHoodMesh(gmesh, pb, mat, Traction(pb.dim));

    // Symmetric saddle point matrix (zero pressure block). LDL^T without pivoting works here
    // (AMD ordering) and gives the same errors as LU, several times faster
    LinearAnalysis an(cmesh, SolverType::ELDLt);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    std::vector<std::string> ScalarNames = {"Pressure","ExactPressure"};
    std::vector<std::string> VectorNames = {"Velocity","ExactVelocity"};
    VTUGenerator::PrintResults(cmesh,"resStokesTH" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

//------------------------------------------------------------------------------------------
// PSPG stabilized formulation (Stokes) with equal order linear elements
//------------------------------------------------------------------------------------------

/// Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
VecDouble SolveStabilized(GeoMesh *gmesh, const StokesProblem &pb, int order){
    Stokes *mat = new Stokes(pb.domainId, pb.dim, kDensity, kViscosity);
    SetExactSolution(mat, pb.dim);
    CompMesh *cmesh = CreateEqualOrderMesh(gmesh, pb, mat, Traction(pb.dim), order);

    // the PSPG matrix is not symmetric
    LinearAnalysis an(cmesh, SolverType::ELU);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    std::vector<std::string> ScalarNames = {"Pressure","ExactPressure"};
    std::vector<std::string> VectorNames = {"Velocity","ExactVelocity"};
    VTUGenerator::PrintResults(cmesh,"resStokesPSPG" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

//------------------------------------------------------------------------------------------
// Refinement sequences
//------------------------------------------------------------------------------------------

/// Runs the refinement sequence and returns the errors of velocity (L2, H1) and pressure (L2)
/// (stabilized: equal order elements of the given order)
void RunSequence(const StokesProblem &pb, bool tensor, bool stabilized, const std::vector<int> &ndivs,
                 std::vector<double> &h, std::vector<double> &errU, std::vector<double> &errH1,
                 std::vector<double> &errP, int order = 1){
    for (int ndiv : ndivs){
        // Taylor-Hood and high order PSPG: hierarchical spaces on linear meshes; linear PSPG:
        // linear isoparametric elements
        GeoMesh *gmesh = ReadMesh(pb, tensor, ndiv);

        VecDouble errors = stabilized ? SolveStabilized(gmesh, pb, order) : SolveTaylorHood(gmesh, pb);
        h.push_back(1./ndiv);
        errU.push_back(errors[0]);
        errH1.push_back(errors[1]);
        errP.push_back(errors[2]);
    }
}

/// Taylor-Hood: checks the theoretical rates of u (L2 3, H1 2) and p (L2 2)
void CheckTaylorHood(const StokesProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, false, ndivs, h, errU, errH1, errP);

    const std::string label = "Stokes " + std::to_string(pb.dim) + "D stable - Taylor-Hood " + ElementName(pb.dim, tensor, 2, 1);
    PoissonConvergence::CheckRates(label + " (velocity)", 2, h, errU, errH1);
    PrintPressure(h, errP);
    // The pressure error is bounded by O(h^2), but on these meshes it is still dominated by its
    // coupling with the velocity error and decays faster (rates of 2.2 to 3.5 are observed before
    // it reaches the best approximation level), so only the lower bound is checked
    INFO(label << " (pressure)");
    CHECK(PoissonConvergence::Rates(h, errP).back() >= 2. - 0.25);
}

/// PSPG stabilized: prints the rates. The rates depend on the definition of the stabilization
/// parameter, so they are not checked: the test only checks that every error decreases.
void CheckStabilized(const StokesProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, true, ndivs, h, errU, errH1, errP);

    const std::string label = "Stokes " + std::to_string(pb.dim) + "D stabilized (PSPG) - " + ElementName(pb.dim, tensor, 1, 1);
    PrintTable(label + " (optimal: 2, 1, 1-1.5)", h, errU, errH1, errP);

    INFO(label);
    for (size_t i = 1; i < h.size(); i++){
        INFO("h = " << h[i]);
        CHECK(errU[i] < errU[i-1]);
        CHECK(errH1[i] < errH1[i-1]);
        CHECK(errP[i] < errP[i-1]);
    }
}

/// PSPG stabilized with equal order elements of order k >= 2: checks the optimal rates of u
/// (L2 k+1, H1 k) and p (L2 >= k), obtained with the viscous term in the strong residual
void CheckStabilizedHighOrder(const StokesProblem &pb, bool tensor, int order, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    RunSequence(pb, tensor, true, ndivs, h, errU, errH1, errP, order);

    const std::string label = "Stokes " + std::to_string(pb.dim) + "D stabilized (PSPG) - " + ElementName(pb.dim, tensor, order, order);
    PoissonConvergence::CheckRates(label + " (velocity)", order, h, errU, errH1);
    PrintPressure(h, errP);
    INFO(label << " (pressure)");
    CHECK(PoissonConvergence::Rates(h, errP).back() >= order - 0.25);
}

TEST_CASE("Stokes_2D_Stable_TaylorHood","[Stokes][stable][2D]")
{
    SECTION("Triangles P2/P1"){
        CheckTaylorHood(kProblem2D, false, {4, 8, 16, 32});
    }
    SECTION("Quadrilaterals Q2/Q1"){
        CheckTaylorHood(kProblem2D, true, {4, 8, 16, 32});
    }
}

TEST_CASE("Stokes_3D_Stable_TaylorHood","[Stokes][stable][3D]")
{
    SECTION("Tetrahedra P2/P1"){
        CheckTaylorHood(kProblem3D, false, {2, 4, 8});
    }
    SECTION("Hexahedra Q2/Q1"){
        CheckTaylorHood(kProblem3D, true, {2, 4, 8});
    }
}

TEST_CASE("Stokes_2D_Stabilized_PSPG","[Stokes][stabilized][2D]")
{
    SECTION("Triangles P1/P1"){
        CheckStabilized(kProblem2D, false, {4, 8, 16, 32});
    }
    SECTION("Quadrilaterals Q1/Q1"){
        CheckStabilized(kProblem2D, true, {4, 8, 16, 32});
    }
}

TEST_CASE("Stokes_3D_Stabilized_PSPG","[Stokes][stabilized][3D]")
{
    SECTION("Tetrahedra P1/P1"){
        CheckStabilized(kProblem3D, false, {4, 8, 16});
    }
    SECTION("Hexahedra Q1/Q1"){
        CheckStabilized(kProblem3D, true, {4, 8, 16});
    }
}

TEST_CASE("Stokes_2D_Stabilized_PSPG_HighOrder","[Stokes][stabilized][highorder][2D]")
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

TEST_CASE("Stokes_3D_Stabilized_PSPG_HighOrder","[Stokes][stabilized][highorder][3D]")
{
    SECTION("Tetrahedra P2/P2"){
        CheckStabilizedHighOrder(kProblem3D, false, 2, {2, 4, 8});
    }
    SECTION("Hexahedra Q2/Q2"){
        CheckStabilizedHighOrder(kProblem3D, true, 2, {2, 4, 8});
    }
}
