#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>
#include <sstream>
#include <filesystem>

#include "DataTypes.h"
#include "GeoMesh.h"
#include "LinearAnalysis.h"
#include "MixedCompMesh.h"
#include "GmshTools.h"
#include "VTUGenerator.h"
#include "L2Projection.h"
#include "Elasticity2D.h"
#include "CompMeshTools.h"
#include "InterpolatedBC.h"
#include "EigenSpMatrix.h"
#include "ElementEnriched.h"
#include "Element.h"
#include "GlobalLocalEnrichment.h"
#include "MEFGGlobalLocalTools.h"
#include "MixedElasticity.h"

namespace fs = std::filesystem;

const bool runMixed = true;
const REAL YoungModulus = 1.;
const REAL PoissonRatio = 0.3;

REAL ModElasticity = YoungModulus;

// Defines the problem dimension
const int dimension = 2;

auto exactSol = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU)
{
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL E = YoungModulus;

    u[0] = cos(M_PI*x)*sin(2*M_PI*y);
    u[1] = cos(M_PI*y)*sin(M_PI*x);

    // Gradient of displacement

    gradU(0,0) = -M_PI*sin(M_PI*x)*sin(2*M_PI*y);
    gradU(0,1) = 2*M_PI*cos(M_PI*x)*cos(2*M_PI*y);

    gradU(1,0) = M_PI*cos(M_PI*x)*cos(M_PI*y);
    gradU(1,1) = -M_PI*sin(M_PI*x)*sin(M_PI*y);

    // //Homogeneous BC
    // u[0] = sin(M_PI*x)*sin(2*M_PI*y);
    // u[1] = sin(2*M_PI*x)*sin(M_PI*y);

    // gradU(0,0) =   M_PI*cos(M_PI*x)*sin(2*M_PI*y);
    // gradU(0,1) = 2*M_PI*sin(M_PI*x)*cos(2*M_PI*y);
    // gradU(1,0) = 2*M_PI*cos(2*M_PI*x)*sin(M_PI*y);
    // gradU(1,1) =   M_PI*sin(2*M_PI*x)*cos(M_PI*y);
};

auto forcingFunction = [](const VecDouble &coord, VecDouble &force)
{
    const REAL E = YoungModulus;
    const REAL nu = PoissonRatio;
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL lambda = E*nu/((1.0+nu)*(1.0-2.0*nu));

    const REAL mu = E/(2.0*(1.0+nu));

    double pi = M_PI;
    force[0] = pi*pi*cos(pi*x)*((6.0*mu + lambda)*sin(2.0*pi*y) + (lambda + mu)*sin(pi*y));
    force[1] = pi*pi*sin(pi*x)*((3.0*mu + lambda)*cos(pi*y) + (2.*lambda + 2.*mu)*cos(2*pi*y));

    // //Homogeneous BC
    // const REAL pi2 = M_PI*M_PI;

    // force[0] = pi2*((lambda+6.0*mu)*sin(M_PI*x)*sin(2*M_PI*y)
    //                 - 2.0*(lambda+mu)*cos(2*M_PI*x)*cos(M_PI*y));
    // force[1] = pi2*((lambda+6.0*mu)*sin(2*M_PI*x)*sin(M_PI*y)
    //                 - 2.0*(lambda+mu)*cos(M_PI*x)*cos(2*M_PI*y));
};

auto exactSolb1 = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL E = YoungModulus;
    const REAL nu = PoissonRatio;
    const REAL mu = E/(2.0*(1.0+nu));

    u[0] = -3.*mu*M_PI*cos(M_PI*x);
    u[1] = 0.;
};
auto exactSolb2 = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL E = YoungModulus;
    const REAL nu = PoissonRatio;
    const REAL mu = E/(2.0*(1.0+nu));

    u[0] = 0.;
    u[1] = -mu*M_PI*(2.*cos(2.*M_PI*y)+cos(M_PI*y));
};
auto exactSolb3 = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL E = YoungModulus;
    const REAL nu = PoissonRatio;
    const REAL mu = E/(2.0*(1.0+nu));

    u[0] = mu*M_PI*cos(M_PI*x);
    u[1] = 0.;
};
auto exactSolb4 = [](const VecDouble &coord, VecDouble &u, MatrixDouble &gradU){
    const REAL x = coord[0];
    const REAL y = coord[1];

    const REAL E = YoungModulus;
    const REAL nu = PoissonRatio;
    const REAL mu = E/(2.0*(1.0+nu));

    u[0] = 0.;
    u[1] = mu*M_PI*(2.*cos(2.*M_PI*y)+cos(M_PI*y));
};



bool GenerateGmshMesh(int N, const std::string &geoFile, const std::string &mshFile)
{
    std::ofstream geo(geoFile);

    if (!geo.is_open()) {
        std::cerr << "Error creating GEO file.\n";
        return false;
    }

    geo << std::setprecision(16);

    geo << "SetFactory(\"Built-in\");\n\n";

    geo << "Point(1) = {0, 0, 0, 1};\n";
    geo << "Point(2) = {1, 0, 0, 1};\n";
    geo << "Point(3) = {1, 1, 0, 1};\n";
    geo << "Point(4) = {0, 1, 0, 1};\n\n";

    geo << "Line(1) = {1, 2};\n";
    geo << "Line(2) = {2, 3};\n";
    geo << "Line(3) = {3, 4};\n";
    geo << "Line(4) = {4, 1};\n\n";

    geo << "Curve Loop(1) = {1, 2, 3, 4};\n";
    geo << "Plane Surface(1) = {1};\n\n";

    // Transfinite structured mesh

    geo << "Transfinite Curve {1,2,3,4} = "
        << N+1 << ";\n";

    geo << "Transfinite Surface {1};\n";
    geo << "Recombine Surface {1};\n\n";

    // Physical groups

    geo << "Physical Surface(\"Domain\", 1) = {1};\n";

    geo << "Physical Curve(\"Boundary1\", 2) = "
        << "{1};\n\n";
    geo << "Physical Curve(\"Boundary2\", 3) = "
        << "{2};\n\n";
    geo << "Physical Curve(\"Boundary3\", 4) = "
        << "{3};\n\n";
    geo << "Physical Curve(\"Boundary4\", 5) = "
        << "{4};\n\n";


    geo << "Mesh.ElementOrder = 2;\n";
    geo << "Mesh.RecombineAll = 0;\n";
    geo << "Mesh.MshFileVersion = 4.1;\n";
    geo << "Mesh.Binary = 0;\n";
    geo << "Mesh.Algorithm = 6;\n";

    geo.close();

    // Execute Gmsh

    std::stringstream command;

    command << "gmsh -2 \""
            << geoFile
            // << "\" -o \""
            << "\" -format msh4 -o \""
            << mshFile
            << "\" -v 1";

    std::cout << "\nGenerating mesh N = "
              << N << " x " << N << std::endl;

    int status = std::system(command.str().c_str());

    if (status != 0 || !fs::exists(mshFile)) {
        std::cerr << "Gmsh mesh generation failed.\n";
        return false;
    }

    return true;
}

void CreateModel(CompMesh *cmesh)
{
    Elasticity2D *matelasticity = new Elasticity2D(1, ModElasticity, PoissonRatio, false, 1.0);

    matelasticity->SetExactSolution(exactSol);
    matelasticity->SetForcingFunction(forcingFunction);

    cmesh->InsertMaterial(matelasticity);
    MatrixDouble val1(2,2);
    val1.setZero();

    VecDouble val2(2);
    val2.setZero();

    L2Projection *matbc = new L2Projection(2, dimension-1, BoundaryConditionType::kDirichlet, val1, val2);
    matbc->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc);
    L2Projection *matbc2 = new L2Projection(3, dimension-1, BoundaryConditionType::kDirichlet, val1, val2);
    matbc2->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc2);
    L2Projection *matbc3 = new L2Projection(4, dimension-1, BoundaryConditionType::kDirichlet, val1, val2);
    matbc3->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc3);
    L2Projection *matbc4 = new L2Projection(5, dimension-1, BoundaryConditionType::kDirichlet, val1, val2);
    matbc4->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc4);

    cmesh->AutoBuild();
}


struct MeshResults
{
    int N;
    int elements;
    REAL h;

    REAL error0;
    REAL error1;
    REAL error2;
    REAL error3;

    REAL rate0;
    REAL rate1;
    REAL rate2;
    REAL rate3;
};

void SolveProblem(CompMesh *cmesh, MeshResults &result, const std::string &outputName)
{
    LinearAnalysis an(cmesh, SolverType::ELDLt);

    an.Run();

    // Error vector

    VecDouble errors(4);
    errors.setZero();

    an.PostProcessError(errors);

    result.error0 = sqrt(errors[0]);
    result.error1 = sqrt(errors[1]);
    result.error2 = sqrt(errors[2]);
    result.error3 = sqrt(errors[3]);

    // Strain energy

#ifdef HAS_PETSC

    PETScMatrix *spMat =
        dynamic_cast<PETScMatrix *>(an.GlobalMatrix());

    if (!spMat) {
        std::cerr << "PETSc matrix unavailable.\n";
        return;
    }

    Vec sol = spMat->Solution();
    Vec rhs = spMat->Rhs();

    REAL strainEnergy = 0.0;

    VecDot(sol, rhs, &strainEnergy);

    strainEnergy *= 0.5;

#else

    EigenSpMatrix *spMat = dynamic_cast<EigenSpMatrix *>(an.GlobalMatrix());

    if (!spMat) {
        std::cerr << "Eigen matrix unavailable.\n";
        return;
    }

    VecDouble sol = spMat->Solution();
    VecDouble rhs = spMat->Rhs();

    REAL strainEnergy = (sol.dot(rhs))/2.0;

#endif

    std::cout << std::scientific << std::setprecision(8);

    std::cout << "Errors:\n";

    for (int i = 0; i < 4; i++) {
        std::cout << "Error[" << i << "] = " << errors[i] << std::endl;
    }

    std::cout << "Strain energy = " << strainEnergy << std::endl;

    // VTU output

    std::vector<std::string> ScalarNames = {"SigmaX","SigmaY","TauXY"};
    if (runMixed){
        ScalarNames.push_back({"Pressure"});
        ScalarNames.push_back({"ExactPressure"});
    }

    std::vector<std::string> VectorNames = {"Displacement","ExactDisplacement"};

    VTUGenerator::PrintResults(cmesh, outputName,ScalarNames,VectorNames);
}

// ------------------------------------------------------------
// Write convergence table
// ------------------------------------------------------------

void WriteResults(const std::vector<MeshResults> &results)
{
    std::ofstream csv("convergence.csv");

    csv << "N,Elements,h," << "Error0,Error1,Error2,Error3," << "Rate0,Rate1,Rate2,Rate3\n";

    csv << std::scientific << std::setprecision(12);

    for (const auto &r : results) {

        csv << r.N << ","
            << r.elements << ","
            << r.h << ","

            << r.error0 << ","
            << r.error1 << ","
            << r.error2 << ","
            << r.error3 << ","

            << r.rate0 << ","
            << r.rate1 << ","
            << r.rate2 << ","
            << r.rate3 << "\n";
    }

    csv.close();

    std::cout << "\nResults saved to convergence.csv\n";
}


CompMesh* CreateDisplacementMesh(GeoMesh *gmesh){

    CompMesh* cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric); 
    cmesh->SetDefaultOrder(2);

    int nstate = 2;
    WeakForm * mat = new WeakForm(1,nstate);
    cmesh->InsertMaterial(mat);

    //BC
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    L2Projection * matbc1 = new L2Projection(2,1,BoundaryConditionType::kDirichlet,val1,val2);
    matbc1->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc1);
    L2Projection * matbc2 = new L2Projection(3,1,BoundaryConditionType::kDirichlet,val1,val2);
    matbc2->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc2);
    L2Projection * matbc3 = new L2Projection(4,1,BoundaryConditionType::kDirichlet,val1,val2);
    matbc3->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc3);
    L2Projection * matbc4 = new L2Projection(5,1,BoundaryConditionType::kDirichlet,val1,val2);
    matbc4->SetExactSolution(exactSol);
    cmesh->InsertMaterial(matbc4);
   
    cmesh->AutoBuild();
    
    // cmesh->Print("cmesh_disp.txt");

    return cmesh;

}



CompMesh* CreatePressureMesh(GeoMesh *gmesh){

    CompMesh* cmesh = new CompMesh(gmesh, ApproxType::EHierarquic); 
    cmesh->SetDefaultOrder(1);

    int nstate = 1;
    WeakForm * mat = new WeakForm(1,nstate);
    cmesh->InsertMaterial(mat);

    //BC
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    L2Projection * matbc1 = new L2Projection(2,1,BoundaryConditionType::kNeumann,val1,val2);
    cmesh->InsertMaterial(matbc1);
    L2Projection * matbc2 = new L2Projection(3,1,BoundaryConditionType::kNeumann,val1,val2);
    cmesh->InsertMaterial(matbc2);
    L2Projection * matbc3 = new L2Projection(4,1,BoundaryConditionType::kNeumann,val1,val2);
    cmesh->InsertMaterial(matbc3);
    L2Projection * matbc4 = new L2Projection(5,1,BoundaryConditionType::kNeumann,val1,val2);
    cmesh->InsertMaterial(matbc4);

    // cmesh->CreateDisconnectedElements();
    cmesh->AutoBuild();
    
    // cmesh->Print("cmesh_pressure.txt");

    return cmesh;
}

MixedCompMesh* CreateMixedMesh(std::vector<CompMesh *> &meshvector){

    MixedCompMesh* cmesh = new MixedCompMesh(meshvector);

    MixedElasticity * mat = new MixedElasticity(1,2,YoungModulus,PoissonRatio);
    mat->SetForcingFunction(forcingFunction);
    mat->SetExactSolution(exactSol);
    cmesh->InsertMaterial(mat);

    cmesh->AutoBuild();

    // cmesh->Print("cmesh_mixed.txt");

    return cmesh;
};






// ------------------------------------------------------------
// Main
// ------------------------------------------------------------

int main(int argc, char **args)
{
#ifdef HAS_PETSC
    PetscInitialize(&argc, &args, nullptr, nullptr);
#endif

    // --------------------------------------------------------
    // Refinement levels
    // --------------------------------------------------------

    std::vector<int> refinementLevels =
    {
        4, 8, 16, 32, 64
    };

    fs::create_directories("Meshes");
    fs::create_directories("Results");

    std::vector<MeshResults> results;

    // --------------------------------------------------------
    // Mesh loop
    // --------------------------------------------------------

    for (int N : refinementLevels) {

        std::cout << "\n====================================\n";
        std::cout << "Refinement: " << N << " x " << N << "\n";
        std::cout << "====================================\n";

        std::string baseName = "Meshes/square_" + std::to_string(N);

        std::string geoFile = baseName + ".geo";
        std::string mshFile = baseName + ".msh";

        // Generate mesh

        if (!GenerateGmshMesh(N, geoFile, mshFile)) {
            std::cerr << "Stopping convergence analysis.\n";
            break;
        }

        // Read geometric mesh

        GeoMesh *gmesh = new GeoMesh();

        GmshTools::Read(*gmesh, mshFile);

        // Initialize result
        MeshResults r{};
        r.N = N;
        r.elements = N*N;
        r.h = 1.0/N;
        std::string outputName = "Results/mefResult_" + std::to_string(N);

        // Create computational mesh


        if (runMixed){
            //Create displacement mesh
            CompMesh* cmeshdisp = CreateDisplacementMesh(gmesh);
            
            //Create pressure mesh 
            CompMesh* cmeshpressure = CreatePressureMesh(gmesh);

            std::vector<CompMesh *> meshvector = {cmeshdisp, cmeshpressure};

            MixedCompMesh *cmesh = CreateMixedMesh(meshvector);

            SolveProblem(cmesh, r, outputName);
            results.push_back(r);
            delete cmeshdisp;
            delete cmeshpressure;
            delete cmesh;
            delete gmesh;
        } else {
            CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EIsoparametric);
            CreateModel(cmesh);
            SolveProblem(cmesh, r, outputName);
            results.push_back(r);
            delete cmesh;
            delete gmesh;
        }        
    }

    // --------------------------------------------------------
    // Calculate convergence rates
    //
    // p = log(error_coarse/error_fine) /
    //     log(h_coarse/h_fine)
    // --------------------------------------------------------

    for (size_t i = 1; i < results.size(); i++) {

        const REAL hRatio =
            results[i-1].h/results[i].h;

        auto rate = [hRatio](REAL e1, REAL e2)
        {
            if (e1 <= 0.0 || e2 <= 0.0)
                return 0.0;

            return std::log(e1/e2)/std::log(hRatio);
        };

        results[i].rate0 =
            rate(results[i-1].error0, results[i].error0);

        results[i].rate1 =
            rate(results[i-1].error1, results[i].error1);

        results[i].rate2 =
            rate(results[i-1].error2, results[i].error2);

        results[i].rate3 =
            rate(results[i-1].error3, results[i].error3);
    }

    // Write CSV

    WriteResults(results);

    // Print convergence table

    std::cout << "\n\nCONVERGENCE RESULTS\n";

    std::cout << std::scientific
              << std::setprecision(6);

    std::cout << "N\th\t\t|u|_L2\t\t|p|_L2\t\t|u|_H1\t\t|div u|_L2\n";

    for (const auto &r : results) {

        std::cout << r.N << "\t"
                  << r.h << "\t"
                  << r.rate0 << "\t"
                  << r.rate1 << "\t"
                  << r.rate2 << "\t"
                  << r.rate3 << "\n";
    }

#ifdef HAS_PETSC
    PetscFinalize();
#endif

    return 0;
}