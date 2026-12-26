#include "IncrementalAnalysis.h"
#include "VTUGenerator.h"
#include <iostream>
#include <fstream>
#include <stdio.h>
#include <ios>

IncrementalAnalysis::IncrementalAnalysis(CompMesh *cmesh, SolverType stype, int nsteps, std::vector<L2Projection *> &bcinc, REAL tol, int maxIter) 
    : NonLinearAnalysis(cmesh,stype,tol,maxIter), fNSteps(nsteps){
    fIncrementBC = bcinc;
};


IncrementalAnalysis::IncrementalAnalysis(Arlequin *arl, SolverType stype, int nsteps, std::vector<L2Projection *> &bcinc, REAL tol, int maxIter) 
    : NonLinearAnalysis(arl,stype,tol,maxIter), fNSteps(nsteps){
    fIncrementBC = bcinc;
};

void IncrementalAnalysis::Run(){

    std::vector<VecDouble > increments(fIncrementBC.size());
    //Define the step size for each BC
    for (int i = 0; i < fIncrementBC.size(); i++){
        auto bcval = fIncrementBC[i]->BCValue();
        increments[i] = bcval/fNSteps;
    }
    
    int iStep = 0;
    while (iStep <= fNSteps){
        std::cout << "Computing step... " << iStep << std::endl;
        
        for (int i = 0; i < fIncrementBC.size(); i++){
            fIncrementBC[i]->BCValue() += increments[i] * iStep;
        }

        NonLinearAnalysis::Run();
        iStep++;
    }
}


void IncrementalAnalysis::Run(std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames){
    
    std::vector<VecDouble > increments(fIncrementBC.size());
    std::vector<VecDouble> initialbc(fIncrementBC.size());
    //Define the step size for each BC
    if (fIncrementValue.size() == 0){
        for (int i = 0; i < fIncrementBC.size(); i++){
            auto bcval = fIncrementBC[i]->BCValue();
            initialbc[i] = bcval;
            initialbc[i].setZero();
            increments[i] = bcval/fNSteps;
        }
    } else {
        for (int i = 0; i < fIncrementBC.size(); i++){
            initialbc[i] = fIncrementBC[i]->BCValue();
            increments[i] = fIncrementValue; 
        }
    }
    
    int iStep = 0;
    
    while (iStep < fNSteps+1){
        std::cout << "Computing step... " << iStep << std::endl;
        
        if (fIncrementValue.size() == 0){
            for (int i = 0; i < fIncrementBC.size(); i++){
                fIncrementBC[i]->BCValue() = initialbc[i] + increments[i] * (iStep);
            }
        } else {
            for (int i = 0; i < fIncrementBC.size(); i++){
                fIncrementBC[i]->BCValue() = initialbc[i] + increments[i] * (iStep);
            }
        }
        // std::ofstream output("plasticity.txt",std::ios::app);
        // output << "\n\n------------------STEP = " << iStep << " ------------------" << std::endl;
        NonLinearAnalysis::Run();
        VTUGenerator::PrintResults(MeshVector()[0],filename,scalnames,vecnames,{},iStep);
        {
            // std::ofstream output("integral.txt",std::ios::app);
            // std::vector<std::string> integrate = {"Solution","DerivativeX","DerivativeY"};
            // std::set<int> matid = {6};
            // std::map<std::string,VecDouble> result;
            // MeshVector()[0]->Integrate(matid,integrate,result);
            // REAL E = 1.e10;    
            // REAL nu = 0.48;
            // REAL sigmaY = 848700./sqrt(3.);
            // REAL aux = E/((1.+nu)*(1.-2.*nu));
            // REAL valX = result["DerivativeX"][0];
            // REAL valY = result["DerivativeY"][0];
            // REAL disp =  fIncrementBC[0]->BCValue()[1];// * 2. * E/(sigmaY*10.);
            // output << disp << " " << valX << " " << -valY << "\n";
        }
        iStep++;
    }
}



#ifdef USE_SNES
void IncrementalAnalysis::UpdateSolution(){
    
    this->GlobalMatrix()->ExpandSolution();

    //Updates connect values (SNES returns the full solution, not an increment)
    ForEachConnectDof([this](Connect *c, int k, int ishape, int eq){
        REAL val = this->GlobalMatrix()->GetValueSolution(eq);
        c->SetPreviousSolution(k, c->GetSolution(k,ishape), ishape);
        c->SetSolution(k, val, ishape);
    });
    this->GlobalMatrix()->ClearSolution();
}
#else
void IncrementalAnalysis::UpdateSolution(){
    
    this->GlobalMatrix()->ExpandSolution();

    //Updates connect values with the solution increment
    ForEachConnectDof([this](Connect *c, int k, int ishape, int eq){
        REAL val = this->GlobalMatrix()->GetValueSolution(eq);
        c->SetPreviousSolution(k, c->GetSolution(k,ishape), ishape);
        c->IncrementSolution(k, val, ishape);
    });
    this->GlobalMatrix()->ClearSolution();
}
#endif