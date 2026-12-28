// Arlequin method with the weak forms of the Elasticity module (meshes generated in the code):
//
//  - convergence rates of the Arlequin solution (u_0 outside the patch, u_1 in it) for the linear
//    weak forms with the manufactured solutions of UnitTest/Elasticity/ElasticityExactSolution.h
//    (u = 0 on the boundary of (0,1)^dim), global model on (0,1)^dim, local model on the patch
//    (0.2,0.8)^dim, gluing zone of thickness 0.2, smooth weights, L2 coupling of all the components
//    of the displacement:
//      * Elasticity2D (plane stress), quadrilaterals and triangles, coincident, non-matching and
//        nested meshes, multipliers of the local or of the global model;
//      * Elasticity3D, hexahedra (a light case);
//      * MixedElasticity 2D (plane strain), Taylor-Hood Q2/Q1: both models are mixed meshes and only
//        the primal variable (the displacements) is coupled by the multipliers; the pressures are
//        only weighted;
//  - equivalence with the monomodel solution for coincident meshes (the Arlequin system then has
//    the solution u_0 = u in the whole domain, u_1 = u in the patch) for the weak forms solved by
//    repeated analyses:
//      * ElasticityPositional2D (geometrically nonlinear, NonLinearAnalysis: the coupling written
//        for the Newton increments; constant weights, see the test);
//      * TransientElasticity2D (Newmark, linear TransientAnalysis);
//  - repeated linear solves (non-matching meshes): a linear analysis solves for the solution itself,
//    so the coupling must not depend on the solution of a previous solve (e.g. a time step).
// Results (Arlequin::PrintResults: displacements of the global and local models, with the exact
// ones for the linear weak forms, pressures of the mixed models, multipliers) of the finest mesh of
// each convergence case and of the Arlequin solutions of the equivalence tests in
// results_testArlequinElasticity/: <case>_global0.vtu, <case>_local0.vtu, <case>_multiplier0.vtu.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <catch2/catch.hpp>
#include "Arlequin.h"
#include "CompMesh.h"
#include "Connect.h"
#include "Elasticity2D.h"
#include "Elasticity3D.h"
#include "ElasticityPositional2D.h"
#include "GeoMesh.h"
#include "GeoMeshTools.h"
#include "L2Projection.h"
#include "LinearAnalysis.h"
#include "MixedCompMesh.h"
#include "MixedElasticity.h"
#include "NonLinearAnalysis.h"
#include "TransientAnalysis.h"
#include "TransientElasticity2D.h"
#include "../Elasticity/ElasticityExactSolution.h"

namespace {

const REAL kYoung = 1.;
const REAL kPoisson = 0.3;
const REAL kMu = kYoung / (2. * (1. + kPoisson));
// Lame constant of the Navier equations: plane stress (Elasticity2D), plane strain and 3D
const REAL kLambdaPlaneStress = kYoung * kPoisson / (1. - kPoisson * kPoisson);
const REAL kLambda = kYoung * kPoisson / ((1. + kPoisson) * (1. - 2. * kPoisson));

const ElasticityConvergence::SineSolution<2> kSolution2D = {{{1,1},{2,1}}, {1., 0.5}};
const ElasticityConvergence::SineSolution<3> kSolution3D = {{{1,1,1},{2,1,1},{1,1,2}}, {1., 0.5, 0.5}};

const REAL kPatchStart = 0.2, kPatchEnd = 0.8, kGlueThickness = 0.2;
const std::string kResultDir = "results_testArlequinElasticity";

/// Writes the results of an Arlequin model (silently) in kResultDir
void Print(Arlequin &arl, const std::string &name){
    std::filesystem::create_directories(kResultDir);
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    arl.PrintResults(kResultDir + "/" + name);
    std::cout.rdbuf(coutBuf);
}
const int kVolume = 1, kBoundary = 2;

enum class Model { kElasticity2D, kElasticity3D, kMixed2D };
enum class MeshType { kCoincident, kNonMatching, kNested };

/// Exact solution in the convention of Arlequin::ComputeError: du(d,k) = du_k/dx_d (the
/// elasticity solutions give gradU(k,d))
void ExactArlequin(const Model model, const VecDouble &x, VecDouble &u, MatrixDouble &du){
    MatrixDouble gradU = MatrixDouble::Zero(3, 3);
    if (model == Model::kElasticity3D) kSolution3D.Exact(x, u, gradU);
    else kSolution2D.Exact(x, u, gradU);
    du = gradU.transpose();
}

struct Case {
    Model model = Model::kElasticity2D;
    bool simplex = false;
    int order = 1;          // order of the displacements (Taylor-Hood: pressure order - 1)
    MeshType mesh = MeshType::kCoincident;
    ArlequinMultiplierSpace multiplier = ArlequinMultiplierSpace::kLocal;

    int Dim() const { return model == Model::kElasticity3D ? 3 : 2; }
    std::string Name() const {
        const char *m = model == Model::kElasticity2D ? "Elasticity2D" : (model == Model::kElasticity3D ? "Elasticity3D" : "MixedElasticity2D");
        const char *el = Dim() == 2 ? (simplex ? "tri" : "quad") : (simplex ? "tet" : "hex");
        const char *mt = mesh == MeshType::kCoincident ? "coincident" : (mesh == MeshType::kNonMatching ? "nonmatching" : "nested");
        return std::string(m) + "_" + el + "_p" + std::to_string(order) + "_" + mt
             + (multiplier == ArlequinMultiplierSpace::kGlobal ? "_globalmultipliers" : "");
    }
};

GeoMesh *CreateGeoMesh(int dim, bool simplex, REAL a, REAL b, int n, int matBoundary){
    if (dim == 2) return GeoMeshTools::CreateUniformRectangle(a, a, b, b, n, n, simplex, kVolume, matBoundary);
    const double lo[3] = {a, a, a}, hi[3] = {b, b, b};
    const int nn[3] = {n, n, n};
    return GeoMeshTools::CreateUniformBox(lo, hi, nn, simplex, kVolume, matBoundary);
}

/// Boundary condition of nstate components: homogeneous Dirichlet or Neumann
L2Projection *BoundaryCondition(int dim, int nstate, BoundaryConditionType type){
    MatrixDouble val1 = MatrixDouble::Zero(nstate, nstate);
    VecDouble val2 = VecDouble::Zero(nstate);
    return new L2Projection(kBoundary, dim - 1, type, val1, val2);
}

/// Model of a case on a geometric mesh (the global model has the boundary conditions). The meshes
/// created (the spaces of a mixed mesh too) are appended to owned
CompMesh *CreateModel(GeoMesh *gmesh, const Case &c, bool global, std::vector<CompMesh *> &owned){
    const int dim = c.Dim();
    if (c.model == Model::kMixed2D){
        // spaces of the displacements (order p) and of the pressures (order p - 1)
        std::vector<CompMesh *> spaces;
        for (int ispace = 0; ispace < 2; ispace++){
            const int nstate = ispace == 0 ? dim : 1;
            CompMesh *space = new CompMesh(gmesh, ApproxType::EHierarquic);
            space->Dimension() = dim;
            space->SetDefaultOrder(ispace == 0 ? c.order : c.order - 1);
            space->InsertMaterial(new WeakForm(kVolume, nstate));
            if (global) space->InsertMaterial(BoundaryCondition(dim, nstate, ispace == 0 ? BoundaryConditionType::kDirichlet : BoundaryConditionType::kNeumann));
            space->AutoBuild();
            spaces.push_back(space);
            owned.push_back(space);
        }
        MixedCompMesh *cmesh = new MixedCompMesh(spaces);
        cmesh->Dimension() = dim;
        MixedElasticity *mat = new MixedElasticity(kVolume, dim, kYoung, kPoisson);
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution2D.Force(x, kLambda, kMu, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution2D.Exact(x, u, gradU); });
        cmesh->InsertMaterial(mat);
        cmesh->AutoBuild();
        owned.push_back(cmesh);
        return cmesh;
    }
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->Dimension() = dim;
    cmesh->SetDefaultOrder(c.order);
    if (c.model == Model::kElasticity2D){
        Elasticity2D *mat = new Elasticity2D(kVolume, kYoung, kPoisson, true, 1.);
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution2D.Force(x, kLambdaPlaneStress, kMu, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution2D.Exact(x, u, gradU); });
        cmesh->InsertMaterial(mat);
    } else {
        Elasticity3D *mat = new Elasticity3D(kVolume, kYoung, kPoisson);
        mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){ kSolution3D.Force(x, kLambda, kMu, f); });
        mat->SetExactSolution([](const VecDouble &x, VecDouble &u, MatrixDouble &gradU){ kSolution3D.Exact(x, u, gradU); });
        cmesh->InsertMaterial(mat);
    }
    if (global) cmesh->InsertMaterial(BoundaryCondition(dim, dim, BoundaryConditionType::kDirichlet));
    cmesh->AutoBuild();
    owned.push_back(cmesh);
    return cmesh;
}

/// Numbers of elements per direction of the global and local meshes at a refinement level
void Divisions(MeshType mesh, int level, int &nGlobal, int &nLocal){
    const int r = 1 << level;
    switch (mesh){
        case MeshType::kCoincident:  nGlobal = 5 * r; nLocal = 3 * r; break;  // h = 0.2/r in both
        case MeshType::kNonMatching: nGlobal = 4 * r; nLocal = 4 * r; break;  // 0.25/r and 0.15/r
        case MeshType::kNested:      nGlobal = 5 * r; nLocal = 6 * r; break;  // local h = global h / 2
    }
}

/// Errors of Arlequin::ComputeError at a refinement level; the results are written if print
VecDouble Solve(const Case &c, int level, REAL &h, bool print){
    int nGlobal, nLocal;
    Divisions(c.mesh, level, nGlobal, nLocal);
    h = 1. / nGlobal;
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    GeoMesh *gGlobal = CreateGeoMesh(c.Dim(), c.simplex, 0., 1., nGlobal, kBoundary);
    GeoMesh *gLocal = CreateGeoMesh(c.Dim(), c.simplex, kPatchStart, kPatchEnd, nLocal, -1);
    std::vector<CompMesh *> owned;
    std::vector<CompMesh *> meshes = {CreateModel(gGlobal, c, true, owned), CreateModel(gLocal, c, false, owned)};
    VecDouble errors;
    {
        Arlequin arl(meshes, 1., 0.);
        arl.SetGlueZoneThickness(kGlueThickness);
        arl.SetEpsilon(1.e-3);
        arl.SetWeightType(ArlequinWeightType::kSmooth);
        arl.SetMultiplierSpace(c.multiplier);
        arl.SetUp();
        LinearAnalysis an(&arl, SolverType::ELU, false);
        an.Run();
        const Model model = c.model;
        errors = arl.ComputeError([model](const VecDouble &x, VecDouble &u, MatrixDouble &du){ ExactArlequin(model, x, u, du); });
        if (print) Print(arl, c.Name());
    }
    std::cout.rdbuf(coutBuf);
    for (CompMesh *m : owned) delete m;
    delete gGlobal;
    delete gLocal;
    return errors;
}

/// Checks the rates of the last two levels: L2 >= order + 1 - tol, H1 >= order - tol
void CheckRates(const Case &c, int nlevels, REAL tol){
    std::vector<REAL> h(nlevels);
    std::vector<VecDouble> err(nlevels);
    for (int level = 0; level < nlevels; level++) err[level] = Solve(c, level, h[level], level == nlevels - 1);
    const REAL rL2 = std::log(err[nlevels-2][0] / err[nlevels-1][0]) / std::log(h[nlevels-2] / h[nlevels-1]);
    const REAL rH1 = std::log(err[nlevels-2][1] / err[nlevels-1][1]) / std::log(h[nlevels-2] / h[nlevels-1]);
    std::cout << std::left << std::setw(50) << c.Name() << std::right << std::scientific << std::setprecision(3)
              << " u L2 " << err.back()[0] << " (" << std::fixed << std::setprecision(2) << rL2 << ")"
              << std::scientific << std::setprecision(3) << "  u H1 " << err.back()[1] << " (" << std::fixed
              << std::setprecision(2) << rH1 << ")" << std::scientific << std::setprecision(3)
              << "  gap " << err.back()[6] << std::defaultfloat << std::endl;
    INFO(c.Name());
    CHECK(rL2 > c.order + 1. - tol);
    CHECK(rH1 > c.order - tol);
    // the L2 coupling with coincident meshes imposes u_0 = u_1 in the gluing zone
    if (c.mesh == MeshType::kCoincident) CHECK(err.back()[6] < 1.e-9);
}

//------------------------------------------------------------------------------
// Equivalence with the monomodel solution (coincident meshes)
//------------------------------------------------------------------------------

/// Largest difference between the solutions of the connects of two meshes with the same
/// connects (relative to the largest value of the reference)
REAL SolutionDifference(CompMesh *a, CompMesh *ref){
    REAL diff = 0., norm = 0.;
    REQUIRE(a->NConnects() == ref->NConnects());
    for (int ic = 0; ic < ref->NConnects(); ic++){
        const VecDouble &sa = a->ConnectVec()[ic]->Solution(), &sr = ref->ConnectVec()[ic]->Solution();
        REQUIRE(sa.size() == sr.size());
        if (sr.size() == 0) continue;
        diff = std::max(diff, (sa - sr).cwiseAbs().maxCoeff());
        norm = std::max(norm, sr.cwiseAbs().maxCoeff());
    }
    REQUIRE(norm > 0.);
    return diff / norm;
}

// The loads of the equivalence tests are constant: the products alpha f phi are then integrated
// exactly by the rules of both models (the rules of the Arlequin elements, of higher degree because
// of the smooth weights, would otherwise integrate a non-polynomial load differently from the rules
// of the monomodel, and the solutions would differ by that quadrature error)

/// Model of the positional problem: homogeneous Dirichlet conditions (a non-homogeneous
/// condition imposed by the penalty of L2Projection, 1e20, makes the Arlequin system, with its
/// multipliers, too ill-conditioned for the direct solver) and a dead load large enough for a
/// geometrically nonlinear response
CompMesh *PositionalModel(GeoMesh *gmesh, bool global){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);
    cmesh->Dimension() = 2;
    cmesh->SetDefaultOrder(1);
    ElasticityPositional2D *mat = new ElasticityPositional2D(kVolume, kYoung, kPoisson);
    mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){
        f[0] = 0.4;
        f[1] = -0.8;
    });
    cmesh->InsertMaterial(mat);
    if (global) cmesh->InsertMaterial(BoundaryCondition(2, 2, BoundaryConditionType::kDirichlet));
    cmesh->AutoBuild();
    return cmesh;
}

CompMesh *TransientModel(GeoMesh *gmesh, bool global, REAL dt){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->Dimension() = 2;
    cmesh->SetDefaultOrder(1);
    TransientElasticity2D *mat = new TransientElasticity2D(kVolume, kYoung, kPoisson, true, 0.1, 1., dt);
    // load suddenly applied at t = 0 (the structure vibrates around the static solution)
    mat->SetForcingFunction([](const VecDouble &x, VecDouble &f){
        f[0] = 1.;
        f[1] = -2.;
    });
    cmesh->InsertMaterial(mat);
    if (global) cmesh->InsertMaterial(BoundaryCondition(2, 2, BoundaryConditionType::kDirichlet));
    cmesh->AutoBuild();
    return cmesh;
}

} // namespace

TEST_CASE("ArlequinElasticity_LinearWeakForms", "[Arlequin][Elasticity]")
{
    std::cout << "\nARLEQUIN - linear elasticity weak forms (rates of the last two levels)\n";
    const ArlequinMultiplierSpace global = ArlequinMultiplierSpace::kGlobal;
    // Elasticity2D: quadrilaterals p1 and p2, triangles p1 and p2
    for (int order : {1, 2}){
        for (MeshType mesh : {MeshType::kCoincident, MeshType::kNonMatching}){
            CheckRates({Model::kElasticity2D, false, order, mesh}, 3, 0.3);
            CheckRates({Model::kElasticity2D, true, order, mesh}, 3, 0.3);
        }
    }
    // multipliers of the global model (nested meshes)
    CheckRates({Model::kElasticity2D, false, 1, MeshType::kNested, global}, 3, 0.3);
    CheckRates({Model::kElasticity2D, false, 2, MeshType::kNested, global}, 3, 0.3);
    // Elasticity3D: hexahedra p1
    CheckRates({Model::kElasticity3D, false, 1, MeshType::kCoincident}, 2, 0.5);
    CheckRates({Model::kElasticity3D, false, 1, MeshType::kNonMatching}, 2, 0.5);
}

TEST_CASE("ArlequinElasticity_Mixed", "[Arlequin][Elasticity]")
{
    // Taylor-Hood Q2/Q1 in both models, only the displacements are coupled
    std::cout << "\nARLEQUIN - mixed elasticity (Taylor-Hood Q2/Q1, displacements coupled)\n";
    CheckRates({Model::kMixed2D, false, 2, MeshType::kCoincident}, 3, 0.3);
    CheckRates({Model::kMixed2D, false, 2, MeshType::kNonMatching}, 3, 0.3);
    CheckRates({Model::kMixed2D, true, 2, MeshType::kCoincident}, 3, 0.3);
}

TEST_CASE("ArlequinElasticity_Positional", "[Arlequin][Elasticity]")
{
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    const int nGlobal = 10, nLocal = 6;
    GeoMesh *gGlobal = CreateGeoMesh(2, false, 0., 1., nGlobal, kBoundary);
    GeoMesh *gLocal = CreateGeoMesh(2, false, kPatchStart, kPatchEnd, nLocal, -1);
    GeoMesh *gMono = CreateGeoMesh(2, false, 0., 1., nGlobal, kBoundary);

    CompMesh *mono = PositionalModel(gMono, true);
    {
        NonLinearAnalysis an(mono, SolverType::ELU, 1.e-11, 30);
        an.Run();
    }
    CompMesh *global = PositionalModel(gGlobal, true);
    CompMesh *local = PositionalModel(gLocal, false);
    std::vector<CompMesh *> meshes = {global, local};
    REAL diff, umax = 0.;
    // constant weights (alpha_1 = 1/2 in the gluing elements): the elements keep the rules of the
    // monomodel. The internal forces of the positional formulation are polynomials of higher degree
    // than these rules integrate exactly, so the higher degree rules of the smooth weights (exact)
    // would give a solution that differs from the monomodel one by that quadrature error (~1e-5)
    {
        Arlequin arl(meshes, 1., 0.);
        arl.SetGlueZoneThickness(kGlueThickness);
        arl.SetEpsilon(1.e-3);
        arl.SetWeightType(ArlequinWeightType::kConstant);
        arl.SetUp();
        NonLinearAnalysis an(&arl, SolverType::ELU, 1.e-11, 30, false);
        an.Run();
        diff = SolutionDifference(global, mono);
        Print(arl, "ElasticityPositional2D_quad_p1_coincident");
    }
    for (Connect *c : mono->ConnectVec()) if (c->Solution().size()) umax = std::max(umax, c->Solution().cwiseAbs().maxCoeff());
    std::cout.rdbuf(coutBuf);
    std::cout << "\nARLEQUIN - ElasticityPositional2D, coincident meshes (max |u| = " << std::setprecision(3) << umax
              << "): |u_0 - u_mono| / |u_mono| = " << std::scientific << diff << std::defaultfloat << std::endl;
    CHECK(umax > 0.05);
    CHECK(diff < 1.e-10);
    delete mono;
    delete global;
    delete local;
    delete gMono;
    delete gGlobal;
    delete gLocal;
}

TEST_CASE("ArlequinElasticity_Transient", "[Arlequin][Elasticity]")
{
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    const int nGlobal = 10, nLocal = 6, nsteps = 5;
    const REAL dt = 0.1;
    GeoMesh *gGlobal = CreateGeoMesh(2, false, 0., 1., nGlobal, kBoundary);
    GeoMesh *gLocal = CreateGeoMesh(2, false, kPatchStart, kPatchEnd, nLocal, -1);
    GeoMesh *gMono = CreateGeoMesh(2, false, 0., 1., nGlobal, kBoundary);

    CompMesh *mono = TransientModel(gMono, true, dt);
    {
        TransientAnalysis an(mono, SolverType::ELU, true);
        an.Run(nsteps);
    }
    CompMesh *global = TransientModel(gGlobal, true, dt);
    CompMesh *local = TransientModel(gLocal, false, dt);
    std::vector<CompMesh *> meshes = {global, local};
    REAL diff;
    {
        Arlequin arl(meshes, 1., 0.);
        arl.SetGlueZoneThickness(kGlueThickness);
        arl.SetEpsilon(1.e-3);
        arl.SetWeightType(ArlequinWeightType::kSmooth);
        arl.SetUp();
        TransientAnalysis an(&arl, SolverType::ELU, true, false);
        an.Run(nsteps);
        diff = SolutionDifference(global, mono);
        Print(arl, "TransientElasticity2D_quad_p1_coincident");
    }
    std::cout.rdbuf(coutBuf);
    std::cout << "\nARLEQUIN - TransientElasticity2D (" << nsteps << " Newmark steps), coincident meshes: "
              << "|u_0 - u_mono| / |u_mono| = " << std::scientific << std::setprecision(3) << diff
              << std::defaultfloat << std::endl;
    CHECK(diff < 1.e-8);
    delete mono;
    delete global;
    delete local;
    delete gMono;
    delete gGlobal;
    delete gLocal;
}

TEST_CASE("ArlequinElasticity_RepeatedLinearSolve", "[Arlequin][Elasticity]")
{
    // A linear analysis replaces the solution of the connects (K U = F): solving again, from the
    // solution of the first solve, must give the same solution, multipliers included (with
    // non-matching meshes; the coupling must not add the residual -K_c U of the Newton form)
    std::streambuf *coutBuf = std::cout.rdbuf(nullptr);
    const Case c = {Model::kElasticity2D, false, 2, MeshType::kNonMatching};
    int nGlobal, nLocal;
    Divisions(c.mesh, 1, nGlobal, nLocal);
    GeoMesh *gGlobal = CreateGeoMesh(2, false, 0., 1., nGlobal, kBoundary);
    GeoMesh *gLocal = CreateGeoMesh(2, false, kPatchStart, kPatchEnd, nLocal, -1);
    std::vector<CompMesh *> owned;
    std::vector<CompMesh *> meshes = {CreateModel(gGlobal, c, true, owned), CreateModel(gLocal, c, false, owned)};
    REAL diff = 0., norm = 0.;
    {
        Arlequin arl(meshes, 1., 0.);
        arl.SetGlueZoneThickness(kGlueThickness);
        arl.SetEpsilon(1.e-3);
        arl.SetUp();
        std::vector<std::vector<VecDouble>> first(3);
        for (int isolve = 0; isolve < 2; isolve++){
            LinearAnalysis an(&arl, SolverType::ELU, false);
            an.Run();
            for (int im = 0; im < 3; im++){
                CompMesh *cmesh = arl.MeshVec()[im];
                for (int ic = 0; ic < cmesh->NConnects(); ic++){
                    const VecDouble &sol = cmesh->ConnectVec()[ic]->Solution();
                    if (isolve == 0){
                        first[im].push_back(sol);
                    } else if (sol.size()){
                        diff = std::max(diff, (sol - first[im][ic]).cwiseAbs().maxCoeff());
                        norm = std::max(norm, sol.cwiseAbs().maxCoeff());
                    }
                }
            }
        }
    }
    std::cout.rdbuf(coutBuf);
    std::cout << "\nARLEQUIN - two linear solves, non-matching meshes: max difference / max value = "
              << std::scientific << std::setprecision(3) << diff / norm << std::defaultfloat << std::endl;
    // (the penalty residual 1e20 (0 - u) of L2Projection on the boundary turns the round-off of the
    // boundary values of the first solution into a perturbation ~1e-9; adding -K_c U gives ~1e2)
    CHECK(norm > 0.);
    CHECK(diff < 1.e-7 * norm);
    for (CompMesh *m : owned) delete m;
    delete gGlobal;
    delete gLocal;
}
