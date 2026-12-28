#include "NonLinearAnalysis.h"
#include "Assemble.h"
#include "L2Projection.h"
#include <unordered_set>
#ifdef HAS_PETSC
#include "PETScSolver.h"
#endif

void NonLinearAnalysis::UpdateSolution(){
    
    this->GlobalMatrix()->ExpandSolution();

    //Updates connect values with the Newton increment
    if (this->MeshVector().size() == 1 && this->MeshVector()[0]->NConnects() == 0){
        // Mesh without connects of its own (e.g. a MixedCompMesh, whose connects belong to its
        // spaces and already hold the global sequence numbers): the connects are reached through
        // the elements. A connect is shared by several elements, so each one is incremented once.
        std::unordered_set<Connect *> visited;
        for (Element *el : this->MeshVector()[0]->ElementVec()){
            if (!el) continue;
            for (Connect *c : el->getConnectivity()){
                if (!c || !visited.insert(c).second) continue;
                const int seqnum = c->GetSequenceNumber();
                const int nstate = c->GetNStateVariables();
                const int nshape = c->GetNShapeFunctions();
                if (seqnum < 0 || nshape == 0) continue;
                // DOFs of a connect are stored shape-major: seqnum + ishape*nstate + k
                for (int ishape = 0; ishape < nshape; ishape++){
                    for (int k = 0; k < nstate; k++){
                        int eq = seqnum + ishape*nstate + k;
                        c->IncrementSolution(k, this->GlobalMatrix()->GetValueSolution(eq), ishape);
                    }
                }
            }
        }
    } else {
        ForEachConnectDof([this](Connect *c, int k, int ishape, int eq){
            c->IncrementSolution(k, this->GlobalMatrix()->GetValueSolution(eq), ishape);
        });
    }
    this->GlobalMatrix()->ClearSolution();
}

#ifdef HAS_PETSC

PetscErrorCode NonLinearAnalysis::FormFunction(SNES snes, Vec u, Vec b, void *ptr){
    NonLinearAnalysis *an = static_cast<NonLinearAnalysis * >(ptr);
    an->GlobalMatrix()->ExpandSolution();


    // std::cout << "PrintSol = \n"; 
    // VecView(u,PETSC_VIEWER_STDOUT_WORLD);
    // an->GlobalMatrix()->PrintSolution();
    

    VecScatter  ctx;
    Vec         SolAll;
    //Gathers the solution vector to the master process
    VecScatterCreateToAll(u, &ctx, &SolAll);
    VecScatterBegin(ctx, u, SolAll, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx, u, SolAll, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterDestroy(&ctx);
    // std::cout << "PrintSolAll = \n"; 
    // VecView(SolAll,PETSC_VIEWER_STDOUT_WORLD);
    
    an->ForEachConnectDof([&SolAll](Connect *c, int k, int ishape, int eq){
        PetscInt Ii = eq;
        PetscScalar val;
        VecGetValues(SolAll, 1, &Ii, &val);
        c->SetSolution(k, val, ishape);
    });

    VecDestroy(&SolAll);
    // this->GlobalMatrix()->ClearSolution();
    an->GlobalMatrix()->ZeroRhs();
    an->ComputeRhs();
    
    // std::cout << "FORM FUNCTION Before \n "<< std::endl;
    // VecView(b,PETSC_VIEWER_STDOUT_WORLD);
    
    PETScMatrix *petscmat = dynamic_cast<PETScMatrix *> (an->GlobalMatrix());
    PetscScalar mone = -1.;
    VecScale(petscmat->Rhs(),mone);
    // VecCopy(petscmat->Rhs(),b);
    // VecCopy(petscmat->Rhs(),b);
    VecCopy(u,petscmat->Solution());
    // std::cout << "FORM FUNCTION RHS \n "<< std::endl;
    // an->GlobalMatrix()->PrintRhs();
    // std::cout << "FORM FUNCTION B \n "<< std::endl;
    // VecView(b,PETSC_VIEWER_STDOUT_WORLD);
    

    an->GlobalMatrix()->ClearSolution();
    return 0;
}


PetscErrorCode NonLinearAnalysis::FormJacobian(SNES snes,Vec u,Mat A, Mat B,void *ptr){
    NonLinearAnalysis *an = static_cast<NonLinearAnalysis * >(ptr);
    // an->GlobalMatrix()->MatAssemble();
    an->GlobalMatrix()->ZeroMatrix();
    an->ComputeJacobian();    
    // an->GlobalMatrix()->PrintMatrix();
        // this->GlobalMatrix()->PrintRhs();
    return 0;
}

#endif

void NonLinearAnalysis::Run(){
    fIncremental = true;
    
    REAL NRL2norm = 1000.;
    int iteration = 0;
    
    // //Save Previous solution
    // for (int imesh = 0; imesh < this->MeshVector().size(); imesh++){
    //     for (int inode = 0; inode < this->MeshVector()[imesh]->NNodes(); inode++){
    //         int nstate = this->MeshVector()[imesh]->NState();
    //         for (int istate = 0; istate < nstate; istate++){
    //             REAL Sol = this->MeshVector()[imesh]->NodeVec()[inode]->GetSolution(istate);
    //             this->MeshVector()[imesh]->NodeVec()[inode]->SetPreviousSolution(istate,Sol);
    //         }
    //     }
    // }
#ifdef USE_SNES
    
    PETScMatrix *petscmat = dynamic_cast<PETScMatrix *> (this->GlobalMatrix());
    fSolver = new PETScSolver(this);
    PETScSolver *petscsol = dynamic_cast<PETScSolver *> (this->Solver());

    SNESCreate(PETSC_COMM_WORLD,&fSNES);
    
    SNESSetFunction(fSNES,petscmat->Rhs(),FormFunction,&(*this));
    SNESSetJacobian(fSNES,petscmat->Matrix(),petscmat->Matrix(),FormJacobian,&(*this));

    SNESGetKSP(fSNES,&(*(petscsol->KSPSolver())));
    
    SNESSetFromOptions(fSNES);        
    // SNESView(fSNES,PETSC_VIEWER_STDOUT_WORLD);

    PetscInt iterations = 0;
    PetscReal fgnorm = 0.;
    PetscViewerAndFormat *vf;

    SNESSetForceIteration(fSNES,PETSC_TRUE);
    SNESSetType(fSNES, SNESNEWTONLS);
    SNESLineSearch linesearch;
    SNESGetLineSearch(fSNES, &linesearch);
    // SNESLineSearchSetType(linesearch, SNESLINESEARCHBASIC);
    PetscReal tol = 1.e-6;
    PetscInt maxit = 100;
    SNESSetTolerances(fSNES, tol, tol, tol, maxit, maxit);
    SNESSolve(fSNES,NULL,petscmat->Solution());
    // petscmat->PrintSolution();
    // SNESMonitorSet(fSNES,Monitor,NULL,NULL);
    SNESGetIterationNumber(fSNES,&iterations);
    SNESDestroy(&fSNES);

    UpdateSolution();

    this->GlobalMatrix()->ZeroMatrix();
    this->GlobalMatrix()->ZeroRhs();
    // this->GlobalMatrix()->ZeroSolution();

#else
    //Iterative Process
    while (NRL2norm > fTolerance && iteration < fMaxIterations)
    {   
        std::ofstream output("plasticity.txt",std::ios::app);
        output << "ITERATION = " << iteration << std::endl;
        std::clock_t t3 = std::clock();
        Compute();
        std::clock_t t4 = std::clock();
        std::cout << "Time assembling = " << 1000.*(t4-t3)/CLOCKS_PER_SEC/1000. << "s \n";
        Solve();
        std::clock_t t5 = std::clock();
        std::cout << "Time Solving = " << 1000.*(t5-t4)/CLOCKS_PER_SEC/1000. << "s \n";
        UpdateSolution();
        // this->GlobalMatrix()->PrintMatrix();
        // this->GlobalMatrix()->PrintRhs();
        // this->GlobalMatrix()->PrintSolution();
        NRL2norm = this->GlobalMatrix()->SolutionNorm();
        std::cout << "Iteration " << iteration++ << ", Newton-Raphson residual = " << NRL2norm << std::endl;
        this->GlobalMatrix()->ZeroMatrix();
        this->GlobalMatrix()->ZeroRhs();
        this->GlobalMatrix()->ZeroSolution();
        for (int i=0; i<NEquations(); i++){
            REAL val = 1.e-20;
            this->GlobalMatrix()->AddValueMatrix(i,i,val);
        }
    }
#endif

}
