#include <LinearAnalysis.h>
#include <GmshTools.h>
#include <L2Projection.h>
#include <Elasticity2D.h>
#include <VTUGenerator.h>
#include <catch2/catch.hpp>
#include "PoissonConvergenceTools.h"
#include "ElasticityExactSolution.h"
#include <string>

// Linear elasticity in plane stress on [0,1]x[0,1], u = 0 on the boundary:
//     -div(sigma(u)) = f
// with the manufactured solution
//     u_x = sin(pi x) sin(pi y),   u_y = 0.5 sin(2 pi x) sin(pi y)
// (see ElasticityExactSolution.h). Analogous to UnitTest/Poisson/testPoisson2D.cpp.

const REAL kYoung = 1.;
const REAL kPoisson = 0.3;
// Plane stress: the Navier equations hold with lambda* = E nu / (1 - nu^2)
const REAL kLambda = kYoung*kPoisson/(1. - kPoisson*kPoisson);
const REAL kMu = kYoung/(2.*(1. + kPoisson));

const ElasticityConvergence::SineSolution<2> kSolution2D = {{{1,1},{2,1}}, {1., 0.5}};

auto exactSol2D = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    kSolution2D.Exact(coord, u, gradU);
};

auto forcing2D = [](const VecDouble &coord, VecDouble &force){
    kSolution2D.Force(coord, kLambda, kMu, force);
};

// Physical tags of placa.geo
const int kSurfaceId = 6;
const std::vector<int> kBoundaryIds = {9, 10, 11, 12};

void InsertElasticityMaterials2D(CompMesh *cmesh){
    Elasticity2D * mat = new Elasticity2D(kSurfaceId,kYoung,kPoisson,true,1.);
    mat->SetForcingFunction(forcing2D);
    mat->SetExactSolution(exactSol2D);
    cmesh->InsertMaterial(mat);

    // Homogeneous Dirichlet (both components) on the four sides
    MatrixDouble val1(2,2);
    val1.setZero();
    VecDouble val2(2);
    val2.setZero();
    for (int bcid : kBoundaryIds){
        cmesh->InsertMaterial(new L2Projection(bcid,1,BoundaryConditionType::kDirichlet,val1,val2));
    }
}

/// Solves the problem on the mesh and returns the errors of Elasticity2D::ComputeError:
/// {L2 displacement, energy norm, L2 stress, H1 seminorm}
/// @param approx EIsoparametric: the approximation follows the geometric element (order only
///               sets the integration rule, 2p+2); EHierarquic: hierarchical shape functions
///               of degree order on top of a linear geometric mesh
VecDouble SolveProblem2D(GeoMesh *gmesh, int order, ApproxType approx, int ndiv, bool quad){
    CompMesh * cmesh = new CompMesh(gmesh,approx);
    cmesh->Dimension() = 2;
    cmesh->SetDefaultOrder(order);
    InsertElasticityMaterials2D(cmesh);
    cmesh->AutoBuild();

    LinearAnalysis an(cmesh,SolverType::ELDLt);
    an.Run();

    std::vector<std::string> ScalarNames = {"SigmaX","SigmaY","TauXY"};
    std::vector<std::string> VectorNames = {"Displacement","ExactDisplacement"};
    std::string filename = "resElasticity2D_" + std::to_string(quad) + "_" + std::to_string(static_cast<int>(approx))
                         + "_" + std::to_string(order) + "_" + std::to_string(ndiv);
    VTUGenerator::PrintResults(cmesh,filename,ScalarNames,VectorNames);

    VecDouble errors(4);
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
        errH1.push_back(errors[3]);   // H1 seminorm
    }
    std::string label = std::string("Elasticity 2D - ") + (hierarquic ? "hierarquic " : "isoparametric ")
                      + (quad ? "quadrilateral" : "triangle") + " order " + std::to_string(order);
    PoissonConvergence::CheckRates(label, order, h, errL2, errH1);
}

const std::vector<int> kNDivs = {4, 8, 16, 32};

TEST_CASE("Elasticity_2D_Isoparametric","[Elasticity][isoparametric]")
{
    SECTION("Triangles"){
        for (int order = 1; order <= 3; order++){
            CheckConvergence2D(false, order, kNDivs);
        }
    }
    SECTION("Quadrilaterals"){
        for (int order = 1; order <= 2; order++){
            CheckConvergence2D(true, order, kNDivs);
        }
    }
}

// Hierarchical shape functions of any order on linear triangles and quadrilaterals.
// Run only these with: ./testElasticity2D "[hierarquic]"
TEST_CASE("Elasticity_2D_Hierarquic","[Elasticity][hierarquic]")
{
    const int maxOrder = 6;
    // For high orders the finest meshes would take the errors down to round-off,
    // so a coarser sequence is used (the rate is measured on the two finest meshes)
    auto ndivs = [](int order){
        return order <= 3 ? kNDivs : std::vector<int>{2, 4, 8, 16};
    };
    for (int order = 1; order <= maxOrder; order++){
        DYNAMIC_SECTION("Triangles order " << order){
            CheckConvergence2D(false, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
    for (int order = 1; order <= maxOrder; order++){
        DYNAMIC_SECTION("Quadrilaterals order " << order){
            CheckConvergence2D(true, order, ndivs(order), ApproxType::EHierarquic);
        }
    }
}
