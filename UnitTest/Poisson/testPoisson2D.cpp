#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <VTUGenerator.h>
#include <L2Projection.h>
#include <Poisson.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"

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
VecDouble SolveProblem2D(GeoMesh *gmesh, int order){
    CompMesh * cmesh = new CompMesh(gmesh,ApproxType::EIsoparametric);
    cmesh->Dimension() = 2;
    // Isoparametric shapes ignore the order; it sets the integration rule (2p+2)
    cmesh->SetDefaultOrder(order);
    InsertPoissonMaterials2D(cmesh);
    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    VecDouble errors(3);
    an.PostProcessError(errors);
    return errors;
}

void SolveProblem2DHierarquic(GeoMesh *gmesh, int order){
    CompMesh * cmesh = new CompMesh(gmesh,ApproxType::EHierarquic);
    cmesh->SetDefaultOrder(order);
    cmesh->Dimension() = 2;
    InsertPoissonMaterials2D(cmesh);
    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    std::vector<std::string> ScalarNames, VectorNames;
    ScalarNames = {"Solution","ExactSolution"};
    VectorNames = {"Derivative"};
    VTUGenerator::PrintResults(cmesh,"resultPoisson",ScalarNames,VectorNames);

    VecDouble errors(3);
    an.PostProcessError(errors);
}

/// Runs the refinement sequence with placa.geo and checks the L2 and H1 convergence rates
void CheckConvergence2D(bool quad, int order, const std::vector<int> &ndivs){
    std::vector<double> h, errL2, errH1;
    for (int ndiv : ndivs){
        std::string mesh = PoissonConvergence::GenerateMesh("placa.geo", 2, order, ndiv, "quad", quad ? 1 : 0);
        GeoMesh * gmesh = new GeoMesh();
        GmshTools::Read(*gmesh, mesh);

        VecDouble errors = SolveProblem2D(gmesh, order);
        h.push_back(1./ndiv);
        errL2.push_back(errors[0]);
        errH1.push_back(errors[2]);
    }
    std::string label = std::string(quad ? "Quadrilateral" : "Triangle") + " order " + std::to_string(order);
    PoissonConvergence::CheckRates(label, order, h, errL2, errH1);
}

TEST_CASE("Poisson_2D","[Poisson]")
{
    const std::vector<int> ndivs = {4, 8, 16, 32};

    SECTION("Check Isoparametric 2D"){
        // Triangles of order 1, 2 and 3
        for (int order = 1; order <= 3; order++){
            CheckConvergence2D(false, order, ndivs);
        }
        // Quadrilaterals of order 1 and 2
        for (int order = 1; order <= 2; order++){
            CheckConvergence2D(true, order, ndivs);
        }
    }

    // SECTION("Check 2DHierarquic"){
    //     //Geometric Mesh
    //     GeoMesh * gmesh1 = new GeoMesh();
    //     GmshTools::Read(*gmesh1,"../../../UnitTest/Poisson/placa.msh");
    //     //gmesh1->Print("gmesh.txt");
    //     SolveProblem2DHierarquic(gmesh1, 1);
    // }
}
