#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <Elasticity3D.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "ElasticityExactSolution.h"
#include <string>

// Linear elasticity on [0,1]^3, u = 0 on the boundary:
//     -div(sigma(u)) = f
// with the manufactured solution
//     u_x = sin(pi x) sin(pi y) sin(pi z)
//     u_y = 0.5 sin(2 pi x) sin(pi y) sin(pi z)
//     u_z = 0.5 sin(pi x) sin(pi y) sin(2 pi z)
// (see ElasticityExactSolution.h). Analogous to UnitTest/Poisson/testPoisson3D.cpp.

const REAL kYoung = 1.;
const REAL kPoisson = 0.3;
// Lame constants
const REAL kLambda = kYoung*kPoisson/((1. + kPoisson)*(1. - 2.*kPoisson));
const REAL kMu = kYoung/(2.*(1. + kPoisson));

const ElasticityConvergence::SineSolution<3> kSolution3D = {{{1,1,1},{2,1,1},{1,1,2}}, {1., 0.5, 0.5}};

auto exactSol3D = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    kSolution3D.Exact(coord, u, gradU);
};

auto forcing3D = [](const VecDouble &coord, VecDouble &force){
    kSolution3D.Force(coord, kLambda, kMu, force);
};

// Physical tags of cubo.geo
const int kVolumeId = 14;
const int kBoundaryId = 13;

/// Solves the problem on the mesh and returns the errors of Elasticity3D::ComputeError:
/// {L2 displacement, energy norm, L2 stress, H1 seminorm}
VecDouble SolveProblem3D(GeoMesh *gmesh, int order, ApproxType approx, int ndiv, bool hexa){
    CompMesh * cmesh = new CompMesh(gmesh,approx);
    cmesh->Dimension() = 3;
    // Hierarchical spaces take the order from here; isoparametric shapes ignore it
    // (it only sets the integration rule)
    cmesh->SetDefaultOrder(order);

    Elasticity3D * mat = new Elasticity3D(kVolumeId,kYoung,kPoisson);
    mat->SetForcingFunction(forcing3D);
    mat->SetExactSolution(exactSol3D);
    cmesh->InsertMaterial(mat);

    // Homogeneous Dirichlet (all components) on the six faces
    MatrixDouble val1(3,3);
    val1.setZero();
    VecDouble val2(3);
    val2.setZero();
    cmesh->InsertMaterial(new L2Projection(kBoundaryId,2,BoundaryConditionType::kDirichlet,val1,val2));

    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    // Uncomment to inspect the solutions in ParaView
    std::vector<std::string> ScalarNames = {};
    std::vector<std::string> VectorNames = {"Displacement","ExactDisplacement"};
    std::string filename = "resElasticity3D_" + std::to_string(hexa) + "_" + std::to_string(static_cast<int>(approx))
                         + "_" + std::to_string(order) + "_" + std::to_string(ndiv);
    VTUGenerator::PrintResults(cmesh,filename,ScalarNames,VectorNames);

    VecDouble errors(4);
    an.PostProcessError(errors);
    return errors;
}

/// Runs the refinement sequence with cubo.geo and checks the L2 and H1 convergence rates
void CheckConvergence3D(bool hexa, int order, const std::vector<int> &ndivs,
                        ApproxType approx = ApproxType::EIsoparametric){
    const bool hierarquic = approx != ApproxType::EIsoparametric;
    // Hierarchical spaces are built on linear geometry
    const int geoOrder = hierarquic ? 1 : order;
    std::vector<double> h, errL2, errH1;
    for (int ndiv : ndivs){
        std::string mesh = PoissonConvergence::GenerateMesh("cubo.geo", 3, geoOrder, ndiv, "hexa", hexa ? 1 : 0);
        GeoMesh * gmesh = new GeoMesh();
        GmshTools::Read(*gmesh, mesh);

        VecDouble errors = SolveProblem3D(gmesh, order, approx, ndiv, hexa);
        h.push_back(1./ndiv);
        errL2.push_back(errors[0]);
        errH1.push_back(errors[3]);   // H1 seminorm
    }
    std::string label = std::string("Elasticity 3D - ") + (hierarquic ? "hierarquic " : "isoparametric ")
                      + (hexa ? "hexahedron" : "tetrahedron") + " order " + std::to_string(order);
    PoissonConvergence::CheckRates(label, order, h, errL2, errH1);
}

TEST_CASE("Elasticity_3D_Isoparametric","[Elasticity][isoparametric]")
{
    SECTION("Tetrahedra"){
        CheckConvergence3D(false, 1, {4, 8, 16});
        CheckConvergence3D(false, 2, {2, 4, 8});
        CheckConvergence3D(false, 3, {2, 4, 6});
    }
    SECTION("Hexahedra"){
        CheckConvergence3D(true, 1, {2, 4, 8});
        CheckConvergence3D(true, 2, {2, 4, 6}); // 27-node hexahedra
    }
}

// Run only these with: ./testElasticity3D "[hierarquic]"
TEST_CASE("Elasticity_3D_Hierarquic","[Elasticity][hierarquic]")
{
    // The B matrix of Elasticity3D holds at most kMaxStrainCols = 256 columns (DenseEigen.h),
    // i.e. 85 shape functions: up to order 4 for tetrahedra (35) and order 3 for hexahedra (64)
    const int maxOrderTet = 4;
    const int maxOrderHex = 3;
    // Coarser sequences for the higher orders keep the run time reasonable
    auto ndivs = [](int order) -> std::vector<int> {
        if (order == 1) return {4, 8, 16};
        if (order == 2) return {2, 4, 8};
        return {2, 3, 4};
    };
    for (int order = 1; order <= maxOrderTet; order++){
        DYNAMIC_SECTION("Tetrahedra order " << order){
            CheckConvergence3D(false, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
    for (int order = 1; order <= maxOrderHex; order++){
        DYNAMIC_SECTION("Hexahedra order " << order){
            CheckConvergence3D(true, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
}
