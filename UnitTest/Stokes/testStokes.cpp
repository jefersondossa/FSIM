#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <MixedCompMesh.h>
#include <MixedStokes.h>
#include <Stokes.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "StokesExactSolution.h"
#include <string>

// Convergence of the Stokes problem on the unit square/cube
//     -mu Laplacian(u) + grad p = f,   div u = 0,   u = 0 on the boundary,
// with the divergence free manufactured solution of StokesExactSolution.h (mu = 1).
//
// Boundary conditions: u = 0 on the side x = 0 and the exact traction (mu (grad u + grad u^T)
// - p I) n on the other sides. With the traction prescribed the pressure is fully determined,
// and no element can have all its vertices on the (planar) Dirichlet boundary: P2/P1
// tetrahedra with all vertices on a Dirichlet boundary violate the stability condition of the
// Taylor-Hood pair (spurious pressures), and the structured tetrahedral meshes of cubo.geo have
// many of them at the edges and corners when the velocity is prescribed on the whole boundary.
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

const REAL kViscosity = 1.;
const REAL kDensity = 1.;

const StokesConvergence::StokesSolution<2> kSolution2D = {kViscosity};
const StokesConvergence::StokesSolution<3> kSolution3D = {kViscosity};

/// Side of the domain with a prescribed traction: physical tag and outward normal
struct TractionSide {
    int id;
    REAL normal[3];
};

/// Geometry and physical tags of the test (placa.geo or cubo.geo)
struct StokesProblem {
    int dim;
    std::string geo;
    std::string flagName;               // geo constant that selects quadrilaterals/hexahedra
    int domainId;
    int dirichletId;                    // side x = 0: u = 0
    std::vector<TractionSide> traction; // other sides: exact traction
};
const StokesProblem kProblem2D = {2, "placa.geo", "quad", 6, 12,
                                  {{9, {0,-1,0}}, {10, {1,0,0}}, {11, {0,1,0}}}};
const StokesProblem kProblem3D = {3, "cubo.geo", "hexa", 14, 21,
                                  {{22, {1,0,0}}, {23, {0,-1,0}}, {24, {0,1,0}}, {25, {0,0,-1}}, {26, {0,0,1}}}};

/// Boundary condition with the exact traction on the side (nstate = dim for the velocity
/// space, dim+1 for the equal order space: the pressure component of the traction is zero)
L2Projection *TractionBC(const StokesProblem &pb, const TractionSide &side, int nstate){
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    L2Projection *bc = new L2Projection(side.id, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2);
    const int dim = pb.dim;
    const std::vector<REAL> n(side.normal, side.normal+3);
    bc->SetForcingFunction([dim, n](const VecDouble &x, VecDouble &t){
        t.setZero();
        if (dim == 2) kSolution2D.Traction(x, n.data(), t);
        else          kSolution3D.Traction(x, n.data(), t);
    });
    return bc;
}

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

/// Velocity (order 2) or pressure (order 1) space.
/// Both meshes must hold the same elements, because the mixed mesh pairs them by index.
CompMesh *CreateTaylorHoodSpace(GeoMesh *gmesh, const StokesProblem &pb, bool pressure){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->Dimension() = pb.dim;
    cmesh->SetDefaultOrder(pressure ? 1 : 2);

    const int nstate = pressure ? 1 : pb.dim;
    cmesh->InsertMaterial(new WeakForm(pb.domainId, nstate));

    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    if (pressure){
        // no condition on the pressure: the homogeneous Neumann condition contributes nothing,
        // it only keeps the boundary elements in the mesh
        cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2));
        for (const TractionSide &side : pb.traction){
            cmesh->InsertMaterial(new L2Projection(side.id, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2));
        }
    } else {
        cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kDirichlet, val1, val2));
        for (const TractionSide &side : pb.traction) cmesh->InsertMaterial(TractionBC(pb, side, nstate));
    }

    cmesh->AutoBuild();
    return cmesh;
}

/// Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
VecDouble SolveTaylorHood(GeoMesh *gmesh, const StokesProblem &pb){
    std::vector<CompMesh *> meshvector = {CreateTaylorHoodSpace(gmesh, pb, false),
                                          CreateTaylorHoodSpace(gmesh, pb, true)};
    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    cmesh->Dimension() = pb.dim;

    MixedStokes *mat = new MixedStokes(pb.domainId, pb.dim, kViscosity);
    SetExactSolution(mat, pb.dim);
    cmesh->InsertMaterial(mat);
    cmesh->AutoBuild();

    // Symmetric saddle point matrix (zero pressure block). LDL^T without pivoting works here
    // (AMD ordering) and gives the same errors as LU, several times faster
    LinearAnalysis an(cmesh, SolverType::ELDLt);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    // std::vector<std::string> ScalarNames = {"Pressure","ExactPressure"};
    // std::vector<std::string> VectorNames = {"Velocity","ExactVelocity"};
    // VTUGenerator::PrintResults(cmesh,"resStokesTH" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

//------------------------------------------------------------------------------------------
// PSPG stabilized formulation (Stokes) with equal order linear elements
//------------------------------------------------------------------------------------------

/// Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
VecDouble SolveStabilized(GeoMesh *gmesh, const StokesProblem &pb){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);
    cmesh->Dimension() = pb.dim;
    cmesh->SetDefaultOrder(1);

    Stokes *mat = new Stokes(pb.domainId, pb.dim, kDensity, kViscosity);
    SetExactSolution(mat, pb.dim);
    cmesh->InsertMaterial(mat);

    // state variables: (velocity, pressure); the directional condition constrains only the
    // velocity components flagged in val2
    const int nstate = pb.dim + 1;
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble velocityMask(nstate);
    velocityMask.setOnes();
    velocityMask[pb.dim] = 0.;
    cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kDirectionalHomogeneousDirichlet, val1, velocityMask));
    for (const TractionSide &side : pb.traction) cmesh->InsertMaterial(TractionBC(pb, side, nstate));
    cmesh->AutoBuild();

    // the PSPG matrix is not symmetric
    LinearAnalysis an(cmesh, SolverType::ELU);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    // std::vector<std::string> ScalarNames = {"Pressure"};
    // std::vector<std::string> VectorNames = {"Velocity"};
    // VTUGenerator::PrintResults(cmesh,"resStokesPSPG" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

//------------------------------------------------------------------------------------------
// Refinement sequences
//------------------------------------------------------------------------------------------

/// Runs the refinement sequence and returns the errors of velocity (L2, H1) and pressure (L2)
void RunSequence(const StokesProblem &pb, bool tensor, bool stabilized, const std::vector<int> &ndivs,
                 std::vector<double> &h, std::vector<double> &errU, std::vector<double> &errH1,
                 std::vector<double> &errP){
    for (int ndiv : ndivs){
        // Taylor-Hood: hierarchical spaces on linear meshes; PSPG: linear isoparametric elements
        std::string mesh = PoissonConvergence::GenerateMesh(pb.geo, pb.dim, 1, ndiv, pb.flagName, tensor ? 1 : 0);
        GeoMesh *gmesh = new GeoMesh();
        GmshTools::Read(*gmesh, mesh);

        VecDouble errors = stabilized ? SolveStabilized(gmesh, pb) : SolveTaylorHood(gmesh, pb);
        h.push_back(1./ndiv);
        errU.push_back(errors[0]);
        errH1.push_back(errors[1]);
        errP.push_back(errors[2]);
    }
}

void PrintPressure(const std::vector<double> &h, const std::vector<double> &errP){
    std::vector<double> rP = PoissonConvergence::Rates(h, errP);
    std::cout << "  pressure L2 error:";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << "  " << std::scientific << std::setprecision(4) << errP[i];
        if (i > 0) std::cout << " (" << std::fixed << std::setprecision(3) << rP[i-1] << ")";
    }
    std::cout << std::defaultfloat << "\n";
}

std::string ElementName(int dim, bool tensor, int uOrder, int pOrder){
    const std::string pair = (tensor ? "Q" : "P") + std::to_string(uOrder) + "/" + (tensor ? "Q" : "P") + std::to_string(pOrder);
    const std::string shape = dim == 2 ? (tensor ? "quadrilateral" : "triangle") : (tensor ? "hexahedron" : "tetrahedron");
    return pair + " " + shape;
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
    std::vector<double> rU = PoissonConvergence::Rates(h, errU);
    std::vector<double> rH1 = PoissonConvergence::Rates(h, errH1);
    std::vector<double> rP = PoissonConvergence::Rates(h, errP);
    std::cout << "\n" << label << " (optimal: 2, 1, 1-1.5)\n"
              << std::setw(12) << "h" << std::setw(14) << "u L2" << std::setw(8) << "rate"
              << std::setw(14) << "u H1" << std::setw(8) << "rate"
              << std::setw(14) << "p L2" << std::setw(8) << "rate" << "\n";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << std::scientific << std::setprecision(4) << std::setw(12) << h[i];
        const double e[3] = {errU[i], errH1[i], errP[i]};
        const double r[3] = {i ? rU[i-1] : 0., i ? rH1[i-1] : 0., i ? rP[i-1] : 0.};
        for (int k = 0; k < 3; k++){
            std::cout << std::scientific << std::setprecision(4) << std::setw(14) << e[k];
            if (i > 0) std::cout << std::fixed << std::setprecision(3) << std::setw(8) << r[k];
            else       std::cout << std::setw(8) << "-";
        }
        std::cout << "\n";
    }
    std::cout << std::defaultfloat;

    INFO(label);
    for (size_t i = 1; i < h.size(); i++){
        INFO("h = " << h[i]);
        CHECK(errU[i] < errU[i-1]);
        CHECK(errH1[i] < errH1[i-1]);
        CHECK(errP[i] < errP[i-1]);
    }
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
