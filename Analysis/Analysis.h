#ifndef ANALYSIS_H
#define ANALYSIS_H

#include "Element.h"
#include "CompMesh.h"
#include "Connect.h"
#include "Arlequin.h"
#include "LinearSolver.h"
#include "MatrixType.h"
#include "PETScMatrix.h"

// class Assemble;
class CompMesh;
class Arlequin;
class LinearSolver;

enum class SolverType
{
                EMumps, EIterative, EUmfpack, ECholmod, EKLU, ESPQR, //PETSc supported solvers
                ELU, ELLt, ELDLt, EQR, ECG, EBiCGStab, ELSCG, //Eigen supported solvers
                AMGCLBiCGStab // AMGCL-Demidov solvers
};

class Analysis
{
protected:
    
    std::vector<CompMesh *> fMeshVector;
    SolverType fSolverType;
    Arlequin* fArlequin = nullptr;
    bool fReducedArlequin = false;

    //PetscVariable
    MatrixType       *fGlobalMatrix = nullptr;
    LinearSolver     *fSolver = nullptr;

    /// Calls f(connect, istate, ishape, eq) for every DOF of every connect of every mesh,
    /// where eq is the global equation number used by the assembly:
    /// startDOF(mesh) + seqnum + ishape*nstate + istate.
    template<class F>
    void ForEachConnectDof(F &&f){
        int nstartDOF = 0;
        for (int imesh = 0; imesh < static_cast<int>(fMeshVector.size()); imesh++){
            if (imesh > 0) nstartDOF += fMeshVector[imesh-1]->NGlobalDOF();
            for (Connect *c : fMeshVector[imesh]->ConnectVec()){
                if (!c) continue;
                const int seqnum = c->GetSequenceNumber();
                const int nstate = c->GetNStateVariables();
                const int nshape = c->GetNShapeFunctions();
                if (seqnum < 0 || nshape == 0) continue;
                for (int ishape = 0; ishape < nshape; ishape++){
                    for (int k = 0; k < nstate; k++){
                        f(c, k, ishape, nstartDOF + seqnum + ishape*nstate + k);
                    }
                }
            }
        }
    }

public:
    
    
    Analysis() = default;

    Analysis(CompMesh *cmesh, SolverType stype);

    Analysis(Arlequin *arl, SolverType stype, bool reduced = true);
    
    int NEquations();

    MatrixType * GlobalMatrix() {return fGlobalMatrix;}

    std::vector<CompMesh *> &MeshVector(){return fMeshVector;}

    virtual void Compute() = 0;
    virtual void ComputeJacobian() = 0;
    virtual void ComputeRhs() = 0;
    virtual void UpdateSolution() = 0;
    Arlequin *ArlequinModel(){return fArlequin;}

    void Solve();
    void AllocateMonomodel();
    void AllocateArlequin();

    SolverType &SType(){return fSolverType;}
    void SetSolverType(SolverType stype){
        fSolverType = stype;
    }
    
    virtual void Run();

    void PostProcessError(VecDouble &errorsTotal);
    
    virtual ~Analysis() = default;

    LinearSolver *Solver(){return fSolver;}

    void PrintGlobalMatrix(){
        fGlobalMatrix->PrintMatrix();
    }

    void PrintGlobalRhs(){
        fGlobalMatrix->PrintRhs();
    }

     void PrintSolution(){
        fGlobalMatrix->PrintSolution();
    }

};





#endif