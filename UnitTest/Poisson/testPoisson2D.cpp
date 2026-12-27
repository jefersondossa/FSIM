#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <Poisson.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "VTUGenerator.h"
#include <string>

// -Laplacian(u) = f on [0,1]x[0,1], u = 0 on the boundary.
// The solution is not polynomial, so no finite element space reproduces it
// exactly and the error decays at the theoretical rates for every order.
auto exactSol2D = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const auto &x=coord[0];
    const auto &y=coord[1];

    u[0] = std::sin(M_PI*x)*std::sin(M_PI*y);
    gradU(0,0) = M_PI*std::cos(M_PI*x)*std::sin(M_PI*y);
    gradU(1,0) = M_PI*std::sin(M_PI*x)*std::cos(M_PI*y);
};

auto forcing2D = [](const VecDouble &coord, VecDouble &force){
    const auto &x=coord[0];
    const auto &y=coord[1];
    force[0] = 2.*M_PI*M_PI*std::sin(M_PI*x)*std::sin(M_PI*y);
};

// Physical tags of placa.geo
const int kSurfaceId = 6;
const std::vector<int> kBoundaryIds = {9, 10, 11, 12};

void InsertPoissonMaterials2D(CompMesh *cmesh){
    Poisson * mat = new Poisson(kSurfaceId,2,1);
    mat->SetForcingFunction(forcing2D);
    mat->SetExactSolution(exactSol2D);
    cmesh->InsertMaterial(mat);

    // Homogeneous Dirichlet on the four sides
    MatrixDouble val1(1,1);
    val1.setZero();
    VecDouble val2(1);
    val2.setZero();
    for (int bcid : kBoundaryIds){
        cmesh->InsertMaterial(new L2Projection(bcid,1,BoundaryConditionType::kDirichlet,val1,val2));
    }
}

/// Solves the problem on the mesh and returns the errors {L2, H1 seminorm, H1}
/// @param approx EIsoparametric: the approximation follows the geometric element (order only
///               sets the integration rule, 2p+2); EHierarquic: hierarchical shape functions
///               of degree order on top of a linear geometric mesh
VecDouble SolveProblem2D(GeoMesh *gmesh, int order, ApproxType approx, int ndiv, bool quad){
    CompMesh * cmesh = new CompMesh(gmesh,approx);
    cmesh->Dimension() = 2;
    cmesh->SetDefaultOrder(order);
    InsertPoissonMaterials2D(cmesh);
    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    std::vector<std::string> ScalarNames, VectorNames;
    ScalarNames = {"Solution","ExactSolution"};
    VectorNames = {"Derivative","ExactDerivative"};

    std::string filename = "resPoisson2D_"+  std::to_string(quad) + "_" + std::to_string(static_cast<int>(approx)) + "_" + std::to_string(order) + "_" + std::to_string(ndiv); 
    // VTUGenerator::PrintResults(cmesh,filename,ScalarNames,VectorNames); 


    VecDouble errors(3);
    an.PostProcessError(errors);
    return errors;
}

/// Runs the refinement sequence with placa.geo and checks the L2 and H1 convergence rates
void CheckConvergence2D(bool quad, int order, const std::vector<int> &ndivs,
                        ApproxType approx = ApproxType::EIsoparametric){
    const bool hierarquic = approx != ApproxType::EIsoparametric;
    // Hierarchical spaces are built on straight (order 1) geometric elements
    const int geoOrder = hierarquic ? 1 : order;

    std::vector<double> h, errL2, errH1;
    for (int ndiv : ndivs){
        std::string mesh = PoissonConvergence::GenerateMesh("placa.geo", 2, geoOrder, ndiv, "quad", quad ? 1 : 0);
        GeoMesh * gmesh = new GeoMesh();
        GmshTools::Read(*gmesh, mesh);

        VecDouble errors = SolveProblem2D(gmesh, order, approx, ndiv, quad);
        h.push_back(1./ndiv);
        errL2.push_back(errors[0]);
        errH1.push_back(errors[2]);
    }
    std::string label = std::string(hierarquic ? "Hierarquic " : "Isoparametric ")
                      + (quad ? "quadrilateral" : "triangle") + " order " + std::to_string(order);
    PoissonConvergence::CheckRates(label, order, h, errL2, errH1);
}

const std::vector<int> kNDivs = {4, 8, 16, 32};

TEST_CASE("Poisson_2D_Isoparametric","[Poisson][isoparametric]")
{
    SECTION("Check Isoparametric 2D"){
        // Triangles of order 1, 2 and 3
        for (int order = 1; order <= 3; order++){
            CheckConvergence2D(false, order, kNDivs);
        }
        // Quadrilaterals of order 1 and 2
        for (int order = 1; order <= 2; order++){
            CheckConvergence2D(true, order, kNDivs);
        }
    }
}

// Hierarchical shape functions of any order on linear triangles and quadrilaterals.
// Each element type and order runs in its own section, so a failure is reported per case.
// Run only these with: ./testPoisson2D "[hierarquic]"
TEST_CASE("Poisson_2D_Hierarquic","[Poisson][hierarquic]")
{
    const int maxOrder = 6;
    // For high orders the finest meshes would take the errors down to round-off,
    // so a coarser sequence is used (the rate is measured on the two finest meshes)
    auto ndivs = [](int order){
        return order <= 3 ? kNDivs : std::vector<int>{2, 4, 8, 16};
    };
    for (int order = 1; order <= maxOrder; order++){
        DYNAMIC_SECTION("Check Hierarquic 2D - triangles order " << order){
            CheckConvergence2D(false, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
    for (int order = 1; order <= maxOrder; order++){
        DYNAMIC_SECTION("Check Hierarquic 2D - quadrilaterals order " << order){
            CheckConvergence2D(true, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
}
