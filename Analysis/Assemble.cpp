#include "Assemble.h"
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


namespace {
// Coupling (Lagrange multipliers) contributions of the Arlequin model, computed by the model on the
// intersections of the multiplier elements with the global and local elements
void AssembleArlequinCoupling(Analysis *fAnalysis, bool matrix, bool rhs){
    const int start[3] = {0, fAnalysis->MeshVector()[0]->NGlobalDOF(),
                          fAnalysis->MeshVector()[0]->NGlobalDOF() + fAnalysis->MeshVector()[1]->NGlobalDOF()};
    fAnalysis->ArlequinModel()->AssembleCoupling(fAnalysis->GlobalMatrix(), start, matrix, rhs, fAnalysis->IncrementalForm());
}
} // namespace

void Assemble::Coupling(Analysis *fAnalysis, int startDOF){
    AssembleArlequinCoupling(fAnalysis, true, true);
}

void Assemble::CouplingMatrix(Analysis *fAnalysis, int startDOF){
    AssembleArlequinCoupling(fAnalysis, true, false);
}

void Assemble::CouplingVector(Analysis *fAnalysis, int startDOF){
    AssembleArlequinCoupling(fAnalysis, false, true);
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
