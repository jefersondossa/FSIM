#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <MixedCompMesh.h>
#include <MixedElasticity.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "ElasticityExactSolution.h"
#include <string>

// Convergence of the mixed displacement-pressure formulation (MixedElasticity) with the
// lowest order Taylor-Hood elements: continuous displacements of order 2 and continuous
// pressures of order 1 (P2/P1 on triangles and tetrahedra, Q2/Q1 on quadrilaterals and
// hexahedra), built with hierarchical shape functions on linear geometric meshes.
//
// The problem is -div(sigma) = f with sigma = 2G dev(eps(u)) + p I and p = K div(u)
// (plane strain in 2D), u = 0 on the boundary, and the manufactured solutions of
// ElasticityExactSolution.h. Expected rates (Taylor-Hood):
//     |u - u_h|_L2 ~ h^3,   |u - u_h|_H1 ~ h^2,   |p - p_h|_L2 ~ h^2.
//
// nu = 0.3: these manufactured solutions have div(u) = O(1), so for nu -> 0.5 the pressure
// p = K div(u) becomes huge and the displacement error stays dominated by the pressure
// approximation (a term ~ |p - p_h|/G) far beyond the meshes used here; the theoretical
// rates would only show up on much finer meshes.

const REAL kYoung = 1.;
const REAL kPoisson = 0.3;
// Lame constants (plane strain in 2D: same Navier equations as in 3D)
const REAL kLambda = kYoung*kPoisson/((1. + kPoisson)*(1. - 2.*kPoisson));
const REAL kMu = kYoung/(2.*(1. + kPoisson));

const int kDispOrder = 2;
const int kPressureOrder = 1;

const ElasticityConvergence::SineSolution<2> kSolution2D = {{{1,1},{2,1}}, {1., 0.5}};
const ElasticityConvergence::SineSolution<3> kSolution3D = {{{1,1,1},{2,1,1},{1,1,2}}, {1., 0.5, 0.5}};

/// Geometry and physical tags of the test (placa.geo or cubo.geo)
struct MixedProblem {
    int dim;
    std::string geo;
    std::string flagName;          // geo constant that selects quadrilaterals/hexahedra
    int domainId;
    std::vector<int> boundaryIds;
};
const MixedProblem kProblem2D = {2, "placa.geo", "quad", 6, {9, 10, 11, 12}};
const MixedProblem kProblem3D = {3, "cubo.geo", "hexa", 14, {13}};

/// Displacement (order 2, Dirichlet conditions) or pressure (order 1, no conditions) space.
/// Both meshes must hold the same elements, because the mixed mesh pairs them by index: the
/// boundary elements of the pressure mesh get a homogeneous Neumann condition (no contribution).
CompMesh *CreateSpace(GeoMesh *gmesh, const MixedProblem &pb, bool pressure){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->Dimension() = pb.dim;
    cmesh->SetDefaultOrder(pressure ? kPressureOrder : kDispOrder);

    const int nstate = pressure ? 1 : pb.dim;
    cmesh->InsertMaterial(new WeakForm(pb.domainId, nstate));

    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    const BoundaryConditionType bc = pressure ? BoundaryConditionType::kNeumann : BoundaryConditionType::kDirichlet;
    for (int bcid : pb.boundaryIds){
        cmesh->InsertMaterial(new L2Projection(bcid, pb.dim-1, bc, val1, val2));
    }
    cmesh->AutoBuild();
    return cmesh;
}

/// Solves the mixed problem and returns the errors of MixedElasticity::ComputeError:
/// {L2 displacement, L2 pressure, H1 seminorm of the displacement, L2 of div(u)}
VecDouble SolveMixed(GeoMesh *gmesh, const MixedProblem &pb){
    std::vector<CompMesh *> meshvector = {CreateSpace(gmesh, pb, false), CreateSpace(gmesh, pb, true)};
    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    cmesh->Dimension() = pb.dim;

    MixedElasticity *mat = new MixedElasticity(pb.domainId, pb.dim, kYoung, kPoisson);
    if (pb.dim == 2){
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution2D.Force(x, kLambda, kMu, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution2D.Exact(x, u, gradU); });
    } else {
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution3D.Force(x, kLambda, kMu, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution3D.Exact(x, u, gradU); });
    }
    cmesh->InsertMaterial(mat);
    cmesh->AutoBuild();

    LinearAnalysis an(cmesh, SolverType::ELDLt);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    // std::vector<std::string> ScalarNames = {"Pressure","ExactPressure"};
    // std::vector<std::string> VectorNames = {"Displacement","ExactDisplacement"};
    // VTUGenerator::PrintResults(cmesh,"resMixed" + std::to_string(pb.dim) + "D",ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

/// Runs the refinement sequence and checks the rates of u (L2, H1) and p (L2)
void CheckMixedConvergence(const MixedProblem &pb, bool tensor, const std::vector<int> &ndivs){
    std::vector<double> h, errU, errH1, errP;
    for (int ndiv : ndivs){
        // Hierarchical spaces are built on linear geometric elements
        std::string mesh = PoissonConvergence::GenerateMesh(pb.geo, pb.dim, 1, ndiv, pb.flagName, tensor ? 1 : 0);
        GeoMesh *gmesh = new GeoMesh();
        GmshTools::Read(*gmesh, mesh);

        VecDouble errors = SolveMixed(gmesh, pb);
        h.push_back(1./ndiv);
        errU.push_back(errors[0]);
        errP.push_back(errors[1]);
        errH1.push_back(errors[2]);
    }
    const std::string element = pb.dim == 2 ? (tensor ? "Q2/Q1 quadrilateral" : "P2/P1 triangle")
                                            : (tensor ? "Q2/Q1 hexahedron" : "P2/P1 tetrahedron");
    const std::string label = "Mixed elasticity " + std::to_string(pb.dim) + "D - Taylor-Hood " + element;

    // displacement: L2 ~ h^(k+1), H1 ~ h^k with k = 2
    PoissonConvergence::CheckRates(label + " (displacement)", kDispOrder, h, errU, errH1);

    // pressure: L2 ~ h^(k+1) with k = 1
    std::vector<double> rP = PoissonConvergence::Rates(h, errP);
    std::cout << "  pressure L2 error:";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << "  " << std::scientific << std::setprecision(4) << errP[i];
        if (i > 0) std::cout << " (" << std::fixed << std::setprecision(3) << rP[i-1] << ")";
    }
    std::cout << std::defaultfloat << "\n";
    INFO(label << " (pressure)");
    CHECK(rP.back() == Approx(kPressureOrder + 1.).margin(0.25));
}

TEST_CASE("MixedElasticity_2D_TaylorHood","[MixedElasticity][2D]")
{
    SECTION("Triangles P2/P1"){
        CheckMixedConvergence(kProblem2D, false, {4, 8, 16, 32});
    }
    SECTION("Quadrilaterals Q2/Q1"){
        CheckMixedConvergence(kProblem2D, true, {4, 8, 16, 32});
    }
}

// The displacement error has a component coming from the pressure approximation that decays
// faster than h^2 (H1), so the asymptotic rates only show up from h = 1/8 on: coarser
// sequences such as {2,4,8} or {4,6,8} still give H1 rates around 2.3 for Q2/Q1.
// Run only these with: ./testMixedElasticity "[3D]"  (the slowest part of the test)
TEST_CASE("MixedElasticity_3D_TaylorHood","[MixedElasticity][3D]")
{
    SECTION("Tetrahedra P2/P1"){
        CheckMixedConvergence(kProblem3D, false, {4, 8, 12});
    }
    SECTION("Hexahedra Q2/Q1"){
        CheckMixedConvergence(kProblem3D, true, {4, 8, 12});
    }
}
