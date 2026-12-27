#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <Poisson.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "VTUGenerator.h"

// -Laplacian(u) = f on [0,1]^3, u = 0 on the boundary.
auto exactSol3D = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const auto &x=coord[0];
    const auto &y=coord[1];
    const auto &z=coord[2];

    const REAL sx = std::sin(M_PI*x), sy = std::sin(M_PI*y), sz = std::sin(M_PI*z);
    u[0] = sx*sy*sz;
    gradU(0,0) = M_PI*std::cos(M_PI*x)*sy*sz;
    gradU(1,0) = M_PI*sx*std::cos(M_PI*y)*sz;
    gradU(2,0) = M_PI*sx*sy*std::cos(M_PI*z);
};

auto forcing3D = [](const VecDouble &coord, VecDouble &force){
    const auto &x=coord[0];
    const auto &y=coord[1];
    const auto &z=coord[2];
    force[0] = 3.*M_PI*M_PI*std::sin(M_PI*x)*std::sin(M_PI*y)*std::sin(M_PI*z);
};

// Physical tags of cubo.geo
const int kVolumeId = 14;
const int kBoundaryId = 13;

/// Solves the problem on the mesh and returns the errors {L2, H1 seminorm, H1}
VecDouble SolveProblem3D(GeoMesh *gmesh, int order, ApproxType approx, int ndiv, bool hexa){
    CompMesh * cmesh = new CompMesh(gmesh,approx);
    cmesh->Dimension() = 3;
    // Hierarchical spaces take the order from here; isoparametric shapes ignore it
    // (it only sets the integration rule)
    cmesh->SetDefaultOrder(order);

    Poisson * mat = new Poisson(kVolumeId,3,1);
    mat->SetForcingFunction(forcing3D);
    mat->SetExactSolution(exactSol3D);
    cmesh->InsertMaterial(mat);

    // Homogeneous Dirichlet on the six faces
    MatrixDouble val1(1,1);
    val1.setZero();
    VecDouble val2(1);
    val2.setZero();
    cmesh->InsertMaterial(new L2Projection(kBoundaryId,2,BoundaryConditionType::kDirichlet,val1,val2));

    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    std::vector<std::string> ScalarNames, VectorNames;
    ScalarNames = {"Solution","ExactSolution"};
    VectorNames = {"Derivative","ExactDerivative"};

    std::string filename = "resPoisson3D_"+  std::to_string(hexa) + "_" + std::to_string(static_cast<int>(approx)) + "_" + std::to_string(order) + "_" + std::to_string(ndiv); 
    // VTUGenerator::PrintResults(cmesh,filename,ScalarNames,VectorNames); 


    VecDouble errors(3);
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
        errH1.push_back(errors[2]);
    }
    std::string label = std::string(hierarquic ? "Hierarquic " : "Isoparametric ")
                      + (hexa ? "hexahedron" : "tetrahedron") + " order " + std::to_string(order);
    PoissonConvergence::CheckRates(label, order, h, errL2, errH1);
}

TEST_CASE("Poisson_3D_Isoparametric","[Poisson][isoparametric]")
{
    SECTION("Tetrahedra"){
        CheckConvergence3D(false, 1, {4, 8, 16});
        CheckConvergence3D(false, 2, {2, 4, 8});
        CheckConvergence3D(false, 3, {2, 4, 8});
    }
    SECTION("Hexahedra"){
        CheckConvergence3D(true, 1, {2, 4, 8});
        CheckConvergence3D(true, 2, {2, 4, 8}); // 27-node hexahedra
    }
}

TEST_CASE("Poisson_3D_Hierarquic","[Poisson][hierarquic]")
{
    const int maxOrder = 4;
    // Coarser sequences for the higher orders keep the run time reasonable
    auto ndivs = [](int order) -> std::vector<int> {
        if (order == 1) return {4, 8, 16};
        return {2, 4, 8};
    };
    for (int order = 1; order <= maxOrder; order++){
        DYNAMIC_SECTION("Tetrahedra order " << order){
            CheckConvergence3D(false, order, ndivs(order), ApproxType::EHierarquic);
        }
        DYNAMIC_SECTION("Hexahedra order " << order){
            CheckConvergence3D(true, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
}
