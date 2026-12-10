#include "Assemble.h"
#include "CouplingLocal.h"
#include "CouplingGlobal.h"
#include "Arlequin.h"

namespace {
// Upper bound of the number of AddValueMatrix calls of a monomodel assembly
// (sum of nLocDOF^2 over the elements), so the matrix can allocate its buffer once.
void ReserveMonomodelEntries(Analysis *fAnalysis, int mesh){
    std::size_t nEntries = 0;
    for (Element *el : fAnalysis->MeshVector()[mesh]->ElementVec()){
        if (!el) continue;
        const std::size_t n = static_cast<std::size_t>(el->NLocDOF());
        nEntries += n*n;
    }
    fAnalysis->GlobalMatrix()->ReserveMatrixEntries(nEntries);
}
// Global equation of every local DOF of an element. Local DOFs are ordered connect by
// connect, and inside a connect shape-major: local = offset + ishape*nstate + istate;
// the matching global equation is startDOF + seqnum + ishape*nstate + istate.
// Connects without DOFs (nstate*nshape == 0) take no local positions.
void ElementGlobalDofs(Element *el, int startDOF, std::vector<int> &dofs){
    dofs.clear();
    for (Connect *c : el->getConnectivity()){
        const int nstate = c->GetNStateVariables();
        const int nshape = c->GetNShapeFunctions();
        if (nstate*nshape == 0) continue;
        const int first = startDOF + c->GetSequenceNumber();
        for (int k = 0; k < nshape*nstate; k++) dofs.push_back(first + k);
    }
}
} // namespace

void Assemble::Monomodel(Analysis *fAnalysis, int mesh, int startDOF){
    std::cout << "Assembling..." << std::endl;
    ReserveMonomodelEntries(fAnalysis, mesh);

    std::vector<int> dofs;
    MatrixDouble matrix;
    VecDouble rhs;
    for (Element *el : fAnalysis->MeshVector()[mesh]->ElementVec()){
        if (!el) continue;
        const int nLocDOF = el->NLocDOF();
        if (nLocDOF == 0) continue;

        matrix.setZero(nLocDOF,nLocDOF);
        rhs.setZero(nLocDOF);
        el->ComputeElContribution(matrix,rhs);

        ElementGlobalDofs(el, startDOF, dofs);
        const int n = static_cast<int>(dofs.size());
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                fAnalysis->GlobalMatrix()->AddValueMatrix(dofs[i],dofs[j],matrix(i,j));
            }
            fAnalysis->GlobalMatrix()->AddValueRhs(dofs[i],rhs[i]);
        }
    }
}

void Assemble::MonomodelMatrix(Analysis *fAnalysis, int mesh, int startDOF){
    ReserveMonomodelEntries(fAnalysis, mesh);

    std::vector<int> dofs;
    MatrixDouble matrix;
    for (Element *el : fAnalysis->MeshVector()[mesh]->ElementVec()){
        if (!el) continue;
        const int nLocDOF = el->NLocDOF();
        if (nLocDOF == 0) continue;

        matrix.setZero(nLocDOF,nLocDOF);
        el->ComputeElContribution(matrix);

        ElementGlobalDofs(el, startDOF, dofs);
        const int n = static_cast<int>(dofs.size());
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                fAnalysis->GlobalMatrix()->AddValueMatrix(dofs[i],dofs[j],matrix(i,j));
            }
        }
    }
}

void Assemble::MonomodelVector(Analysis *fAnalysis, int mesh, int startDOF){
    std::vector<int> dofs;
    VecDouble rhs;
    for (Element *el : fAnalysis->MeshVector()[mesh]->ElementVec()){
        if (!el) continue;
        const int nLocDOF = el->NLocDOF();
        if (nLocDOF == 0) continue;

        rhs.setZero(nLocDOF);
        el->ComputeElContribution(rhs);

        ElementGlobalDofs(el, startDOF, dofs);
        const int n = static_cast<int>(dofs.size());
        for (int i = 0; i < n; i++){
            fAnalysis->GlobalMatrix()->AddValueRhs(dofs[i],rhs[i]);
        }
    }
}


void Assemble::Coupling(Analysis *fAnalysis, int startDOF){
    
#ifdef HAS_PETSC
    // int rank=0;
    // MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
#endif

    std::cout << "Needs refactor to account hierarquic elements..." << std::endl;
    PanicButton();
    
    int DIM = fAnalysis->MeshVector()[2]->Dimension();
    int DEG = fAnalysis->MeshVector()[2]->GetDefaultOrder();
    int GloDOF = fAnalysis->MeshVector()[0]->NGlobalDOF();
    int LocDOF = fAnalysis->MeshVector()[1]->NGlobalDOF();

    //Lagrange Multipliers
    for (int jelc=0; jelc< fAnalysis->MeshVector()[2]->NElements(); jelc++){
        auto connecL = fAnalysis->MeshVector()[2]->ElementVec()[jelc]->getConnectivityIndices();
        auto *elclocal = dynamic_cast<CouplingLocal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        auto *elcglobal = dynamic_cast<CouplingGlobal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        int jelcoupled = 0;

        //Determine if the coupling element is from global or local model
#ifdef DEBUG_BUILD
        if (!elclocal && !elcglobal) PanicButton();
#endif
        if(elclocal){
            jelcoupled = elclocal->GetLocalIndex();
        } else if (elcglobal){
            jelcoupled = elcglobal->GetGlobalIndex();
        } else {
            PanicButton();
        }
        // if (fAnalysis->MeshVector()[1]->part_elem[jel] == rank) {
            
        int nElNodes = connecL.size();
        int nLocDOF = nElNodes*fAnalysis->MeshVector()[2]->NState();

        std::vector<MatrixDouble> matrix(1);
        matrix[0].resize(nLocDOF,nLocDOF);
        matrix[0].setZero();
        std::vector<VecDouble> rhs(2);
        rhs[0].resize(2*nLocDOF); rhs[1].resize(2*nLocDOF);
        rhs[0].setZero(); rhs[1].setZero();
        VecInt connec;
        int startDOF = 0;
        //Gets the right connectivity
        if(elclocal){
            connec = fAnalysis->MeshVector()[1]->ElementVec()[jelcoupled]->getConnectivityIndices();
            startDOF = GloDOF;
        } else if (elcglobal){
            connec = fAnalysis->MeshVector()[0]->ElementVec()[jelcoupled]->getConnectivityIndices();
        } else {
            PanicButton();
        }
    
        fAnalysis->MeshVector()[2]->ElementVec()[jelc] -> ComputeElContribution(matrix,rhs);
        int nState = fAnalysis->MeshVector()[2]->NState(); 
        int nStateMonomodel = nState;
        // if(fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == EStokes || fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == ENavierStokes) nStateMonomodel++;
        if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab) stabilizeArlequin(fAnalysis,matrix,rhs,jelc);
        
        //Disperse local contributions into the global matrix
        for (int i = 0; i < nElNodes; i++){
            for (int j = 0; j < nElNodes; j++){
                //The COUPLING OPERATOR
                for (int istate = 0; istate < nState; istate++){
                    for (int jstate = 0; jstate < nState; jstate++){
                        if (fabs(matrix[0](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                            int d_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                            int d_j = startDOF + nStateMonomodel*connec[j] + jstate;
                            fAnalysis->GlobalMatrix()->AddValueMatrix(d_i,d_j,matrix[0](nState*i+istate,nState*j+jstate));
                            fAnalysis->GlobalMatrix()->AddValueMatrix(d_j,d_i,matrix[0](nState*i+istate,nState*j+jstate));
                        };
                    }
                }
                //Arlequin Stabilization
                if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab){
                    for (int istate = 0; istate < nState; istate++){
                        for (int jstate = 0; jstate < nState; jstate++){
                            //Diagonal term
                            if (fabs(matrix[1](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                                int dof_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                                int dof_j = GloDOF + LocDOF + nState*connecL[j] + jstate;
                                fAnalysis->GlobalMatrix()->AddValueMatrix(dof_i,dof_j,matrix[1](nState*i+istate,nState*j+jstate));
                            };
                            //Non Diagonal term
                            for (int iarl = 2; iarl < matrix.size(); iarl++){
                                if (fabs(matrix[iarl](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                                    int dof_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                                    int dof_j = startDOF + nStateMonomodel*connec[j] + jstate;
                                    fAnalysis->GlobalMatrix()->AddValueMatrix(dof_i,dof_j,matrix[iarl](nState*i+istate,nState*j+jstate));
                                };
                            }
                        }
                    }
                }           
            };
            //RHS VECTOR
            //COUPLING OPERATOR
            for (int istate = 0; istate < nState; istate++){
                int dof_i = startDOF + nStateMonomodel*connec[i]+istate;
                fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[0][nState*i+istate]);
                
                dof_i = GloDOF + LocDOF + nState*connecL[i]+istate;
                fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[0][nLocDOF+nState*i+istate]);
            }
            //Arlequin Stabilization
            if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab){
                for (int istate = 0; istate < nState; istate++){
                    int dof_i = startDOF + nStateMonomodel*connec[i]+istate;
                    fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[1][nState*i+istate]);
                    
                    dof_i = GloDOF + LocDOF + nState*connecL[i]+istate;
                    fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[1][nLocDOF+nState*i+istate]);
                }
            }
            // dof_i = GloDOF + connec[i];
            // VecSetValues(b,1,&dof_i,&rhsLagMult2[i],ADD_VALUES);

            // //ARLEQUIN STABILIZATION
            // dof_i = GloDOF + LocDOF + connecL[i];
            // VecSetValues(b,1,&dof_i,&RhsArlequin2[i],ADD_VALUES);
        };

    }; // Glue zone
}

void Assemble::CouplingMatrix(Analysis *fAnalysis, int startDOF){
    
#ifdef HAS_PETSC
    // int rank=0;
    // MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
#endif
    int DIM = fAnalysis->MeshVector()[2]->Dimension();
    int DEG = fAnalysis->MeshVector()[2]->GetDefaultOrder();
    int GloDOF = fAnalysis->MeshVector()[0]->NGlobalDOF();
    int LocDOF = fAnalysis->MeshVector()[1]->NGlobalDOF();

    //Lagrange Multipliers
    for (int jelc=0; jelc< fAnalysis->MeshVector()[2]->NElements(); jelc++){
        auto connecL = fAnalysis->MeshVector()[2]->ElementVec()[jelc]->getConnectivityIndices();
        auto *elclocal = dynamic_cast<CouplingLocal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        auto *elcglobal = dynamic_cast<CouplingGlobal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        int jelcoupled = 0;

        //Determine if the coupling element is from global or local model
#ifdef DEBUG_BUILD
        if (!elclocal && !elcglobal) PanicButton();
#endif
        if(elclocal){
            jelcoupled = elclocal->GetLocalIndex();
        } else if (elcglobal){
            jelcoupled = elcglobal->GetGlobalIndex();
        } else {
            PanicButton();
        }
        // if (fAnalysis->MeshVector()[1]->part_elem[jel] == rank) {
            
        int nElNodes = connecL.size();
        int nLocDOF = nElNodes*fAnalysis->MeshVector()[2]->NState();

        std::vector<MatrixDouble> matrix(1);
        matrix[0].resize(nLocDOF,nLocDOF);
        matrix[0].setZero();
        
        VecInt connec;
        int startDOF = 0;
        //Gets the right connectivity
        if(elclocal){
            connec = fAnalysis->MeshVector()[1]->ElementVec()[jelcoupled]->getConnectivityIndices();
            startDOF = GloDOF;
        } else if (elcglobal){
            connec = fAnalysis->MeshVector()[0]->ElementVec()[jelcoupled]->getConnectivityIndices();
        } else {
            PanicButton();
        }
    
        fAnalysis->MeshVector()[2]->ElementVec()[jelc] -> ComputeElContribution(matrix);
        int nState = fAnalysis->MeshVector()[2]->NState(); 
        int nStateMonomodel = nState;
        // if(fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == EStokes || fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == ENavierStokes) nStateMonomodel++;
        std::cout << "Refactor stabilization\n";
        PanicButton();
        // if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab) stabilizeArlequin(fAnalysis,matrix,rhs,jelc);
        
        //Disperse local contributions into the global matrix
        for (int i = 0; i < nElNodes; i++){
            for (int j = 0; j < nElNodes; j++){
                //The COUPLING OPERATOR
                for (int istate = 0; istate < nState; istate++){
                    for (int jstate = 0; jstate < nState; jstate++){
                        if (fabs(matrix[0](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                            int d_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                            int d_j = startDOF + nStateMonomodel*connec[j] + jstate;
                            fAnalysis->GlobalMatrix()->AddValueMatrix(d_i,d_j,matrix[0](nState*i+istate,nState*j+jstate));
                            fAnalysis->GlobalMatrix()->AddValueMatrix(d_j,d_i,matrix[0](nState*i+istate,nState*j+jstate));
                        };
                    }
                }
                //Arlequin Stabilization
                if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab){
                    for (int istate = 0; istate < nState; istate++){
                        for (int jstate = 0; jstate < nState; jstate++){
                            //Diagonal term
                            if (fabs(matrix[1](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                                int dof_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                                int dof_j = GloDOF + LocDOF + nState*connecL[j] + jstate;
                                fAnalysis->GlobalMatrix()->AddValueMatrix(dof_i,dof_j,matrix[1](nState*i+istate,nState*j+jstate));
                            };
                            //Non Diagonal term
                            for (int iarl = 2; iarl < matrix.size(); iarl++){
                                if (fabs(matrix[iarl](nState*i+istate,nState*j+jstate)) >= 1.e-15){
                                    int dof_i = GloDOF + LocDOF + nState*connecL[i] + istate;
                                    int dof_j = startDOF + nStateMonomodel*connec[j] + jstate;
                                    fAnalysis->GlobalMatrix()->AddValueMatrix(dof_i,dof_j,matrix[iarl](nState*i+istate,nState*j+jstate));
                                };
                            }
                        }
                    }
                }           
            };
        };
    }; // Glue zone
}

void Assemble::CouplingVector(Analysis *fAnalysis, int startDOF){
    
#ifdef HAS_PETSC
    // int rank=0;
    // MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
#endif
    int DIM = fAnalysis->MeshVector()[2]->Dimension();
    int DEG = fAnalysis->MeshVector()[2]->GetDefaultOrder();
    int GloDOF = fAnalysis->MeshVector()[0]->NGlobalDOF();
    int LocDOF = fAnalysis->MeshVector()[1]->NGlobalDOF();

    //Lagrange Multipliers
    for (int jelc=0; jelc< fAnalysis->MeshVector()[2]->NElements(); jelc++){
        auto connecL = fAnalysis->MeshVector()[2]->ElementVec()[jelc]->getConnectivityIndices();
        auto *elclocal = dynamic_cast<CouplingLocal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        auto *elcglobal = dynamic_cast<CouplingGlobal *> (fAnalysis->MeshVector()[2]->ElementVec()[jelc]->GetWeakForm());
        int jelcoupled = 0;

        //Determine if the coupling element is from global or local model
#ifdef DEBUG_BUILD
        if (!elclocal && !elcglobal) PanicButton();
#endif
        if(elclocal){
            jelcoupled = elclocal->GetLocalIndex();
        } else if (elcglobal){
            jelcoupled = elcglobal->GetGlobalIndex();
        } else {
            PanicButton();
        }
        // if (fAnalysis->MeshVector()[1]->part_elem[jel] == rank) {
            
        int nElNodes = connecL.size();
        int nLocDOF = nElNodes*fAnalysis->MeshVector()[2]->NState();

        std::vector<VecDouble> rhs(2);
        rhs[0].resize(2*nLocDOF); rhs[1].resize(2*nLocDOF);
        rhs[0].setZero(); rhs[1].setZero();
        VecInt connec;
        int startDOF = 0;
        //Gets the right connectivity
        if(elclocal){
            connec = fAnalysis->MeshVector()[1]->ElementVec()[jelcoupled]->getConnectivityIndices();
            startDOF = GloDOF;
        } else if (elcglobal){
            connec = fAnalysis->MeshVector()[0]->ElementVec()[jelcoupled]->getConnectivityIndices();
        } else {
            PanicButton();
        }
    
        fAnalysis->MeshVector()[2]->ElementVec()[jelc] -> ComputeElContribution(rhs);
        int nState = fAnalysis->MeshVector()[2]->NState(); 
        int nStateMonomodel = nState;
        // if(fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == EStokes || fAnalysis->MeshVector()[2]->getProblemParameters().ProbType() == ENavierStokes) nStateMonomodel++;
        std::cout << "Refactor stabilization \n";
        PanicButton();
        // if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab) stabilizeArlequin(fAnalysis,matrix,rhs,jelc);
        
        //Disperse local contributions into the global matrix
        for (int i = 0; i < nElNodes; i++){

            //RHS VECTOR
            //COUPLING OPERATOR
            for (int istate = 0; istate < nState; istate++){
                int dof_i = startDOF + nStateMonomodel*connec[i]+istate;
                fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[0][nState*i+istate]);
                
                dof_i = GloDOF + LocDOF + nState*connecL[i]+istate;
                fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[0][nLocDOF+nState*i+istate]);
            }
            //Arlequin Stabilization
            if (fAnalysis->ArlequinModel()->getArlequinStabilization() != ENoStab){
                for (int istate = 0; istate < nState; istate++){
                    int dof_i = startDOF + nStateMonomodel*connec[i]+istate;
                    fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[1][nState*i+istate]);
                    
                    dof_i = GloDOF + LocDOF + nState*connecL[i]+istate;
                    fAnalysis->GlobalMatrix()->AddValueRhs(dof_i,rhs[1][nLocDOF+nState*i+istate]);
                }
            }
        };
    }; // Glue zone
}

void Assemble::Arlequin(Analysis *fAnalysis){
    std::cout << "Assembling Global model..." << std::endl;
    int numDOFGlobal = fAnalysis->MeshVector()[0]->NGlobalDOF();
    Monomodel(fAnalysis,0,0);

    std::cout << "Assembling Local model..." << std::endl;
    int numDOFLocal = fAnalysis->MeshVector()[1]->NGlobalDOF();
    Monomodel(fAnalysis,1,numDOFGlobal);

    std::cout << "Assembling Coupling operator..." << std::endl;
    Coupling(fAnalysis,numDOFGlobal+numDOFLocal);
}

void Assemble::ArlequinMatrix(Analysis *fAnalysis){
    std::cout << "Assembling Global model..." << std::endl;
    int numDOFGlobal = fAnalysis->MeshVector()[0]->NGlobalDOF();
    MonomodelMatrix(fAnalysis,0,0);

    std::cout << "Assembling Local model..." << std::endl;
    int numDOFLocal = fAnalysis->MeshVector()[1]->NGlobalDOF();
    MonomodelMatrix(fAnalysis,1,numDOFGlobal);

    std::cout << "Assembling Coupling operator..." << std::endl;
    CouplingMatrix(fAnalysis,numDOFGlobal+numDOFLocal);
}

void Assemble::ArlequinVector(Analysis *fAnalysis){
    std::cout << "Assembling Global model..." << std::endl;
    int numDOFGlobal = fAnalysis->MeshVector()[0]->NGlobalDOF();
    MonomodelVector(fAnalysis,0,0);

    std::cout << "Assembling Local model..." << std::endl;
    int numDOFLocal = fAnalysis->MeshVector()[1]->NGlobalDOF();
    MonomodelVector(fAnalysis,1,numDOFGlobal);

    std::cout << "Assembling Coupling operator..." << std::endl;
    CouplingVector(fAnalysis,numDOFGlobal+numDOFLocal);
}


void Assemble::stabilizeArlequin(Analysis *fAnalysis, std::vector<MatrixDouble> &Stiffness, std::vector<VecDouble> &Rhs, int &element){
    // return;
    //There are in general three main options for taking the norm of a matrix: the L2, L2 and Linfty norms.
    //In eigen they can be simply obtained by:
    // normL2 = mat.norm(); 
    // normL1 = mat.lpNorm<1>(); 
    // normInfty = mat.lpNorm<Infinity>();
    // if (fAnalysis->MeshVector()[0]->getProblemParameters().ProbType() != EPoisson){
    //     // PanicButton();
    // }


    switch (fAnalysis->ArlequinModel()->getArlequinStabilization())
    {
    case ArlequinStabType::ENoStab:
        {
            break;
        }
    
    case ArlequinStabType::EOption1:
        {
            REAL normC = Stiffness[0].norm();
            REAL normE = Stiffness[1].norm();
            REAL normA = Stiffness[2].norm();
            REAL normB = Rhs[1].norm();
            if (normB == 0) normB = 1.e-10;
            if (normA == 0) normA = 1.e-10;
            if (normE == 0) normE = 1.e-10;
            if (normC == 0) PanicButton();
            REAL tArlq = 1.e-0;//std::min({normC/normA, normC/normE, normC/normB});
            Stiffness[1] *= tArlq;
            Stiffness[2] *= tArlq;
            Rhs[1] *= tArlq;
            break;
        }

    case ArlequinStabType::EOption2:
        {
            PanicButton();
            // REAL normC0 = C0.norm();
            // REAL normC1 = C1.norm();
            // REAL normA0 = A0.norm();
            // REAL normA1 = A1.norm();
            // REAL normB0 = b0.norm();
            // REAL normB1 = b1.norm();
            // REAL normE = E.norm();
            // REAL aux1 = std::min({normC0/normA0, normC0/normE, normC0/normB0, normC1/normA1, normC1/normE, normC1/normB1});
            // REAL tArlq0 = aux1;
            // REAL tArlq1 = aux1;
            break;
        }
    
    case ArlequinStabType::EOption3:
        {
            PanicButton();
            // REAL normC0 = C0.norm();
            // REAL normC1 = C1.norm();
            // REAL normA0 = A0.norm();
            // REAL normA1 = A1.norm();
            // REAL normE = E.norm();
            // REAL normB0 = b0.norm();
            // REAL normB1 = b1.norm();
            
            // tArlq0 = std::min({normC0/normA0, normC0/normE, normC0/normB0});
            // tArlq1 = std::min({normC1/normA1, normC1/normE, normC1/normB1});

            // REAL normC = std::min(normC0,normC1);
            // tArlq0 *= normC/normC0;
            // tArlq1 *= normC/normC1;
            break;
        }

    case ArlequinStabType::EOption4:
        {
            // ElCouplingGlobal *elglobal = dynamic_cast<ElCouplingGlobal*> (fAnalysis->MeshVector()[2]->ElementVec()[element]);
            // if (elglobal) return;
            PanicButton();
            REAL normC = Stiffness[0].norm();
            REAL normE = Stiffness[1].norm();
            REAL normA = Stiffness[2].norm();
            REAL normB = Rhs[1].norm();
            if (normB == 0) normB = 1.e-10;
            if (normA == 0) normA = 1.e-10;
            if (normE == 0) normE = 1.e-10;
            if (normC == 0) PanicButton();
            REAL tArlq = std::min({normC/normA, normC/normE, normC/normB});
            Stiffness[1] *= tArlq;
            Stiffness[2] *= tArlq;
            Rhs[1] *= tArlq;
            break;
        }

    case ArlequinStabType::EOption5:
        {
            // REAL normC0 = C0.norm();
            // REAL normC1 = C1.norm();
            // REAL normA1 = A1.norm();
            // REAL normE = E.norm();
            // REAL normB1 = b1.norm();
            // REAL normC = std::min(normC0,normC1);
            // tArlq0 = 0.;
            // tArlq1 = std::min({normC/normA1, normC/normE, normC/normB1});
            break;
        }
    default:
        PanicButton();
        break;
    }

}