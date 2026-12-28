#include "ElementMixed.h"

ElementMixed::ElementMixed(int index, std::vector<Element *> elvector, MixedCompMesh* mesh, WeakForm *wf){
    int DIM = elvector[0]->Dimension();
    fSubElements = elvector;
    this->fIndex = index;
    this->fReference = elvector[0]->Reference();
    this->fMesh = mesh;
    this->fWeakForm = wf;

    fIntegData.fAdimCoord.resize(DIM);

    fIntegData.fA0Inv.resize(DIM,DIM);
    fIntegData.fA0Inv.setZero();
    fIntegData.fAxes0.resize(3,DIM);
    fIntegData.fAxes0.setZero();
    fIntegData.fA0.resize(DIM,DIM);
    fIntegData.fA0.setZero();
    fIntegData.fX.resize(3);
    fIntegData.fX.setZero();
    
    this->nLocDOF = 0;

    for (int i = 0; i < fSubElements.size(); i++){
        int locdof = fSubElements[i]->NLocDOF();
        this->nLocDOF += locdof;
    }
    
};

Element *ElementMixed::Clone() const {
    return new ElementMixed(*this);
};

void ElementMixed::ComputeElContribution(MatrixDouble &jacobianNRMatrix, VecDouble &rhsVector){

    if (!this->fWeakForm && !fSubElements[0]->GetWeakForm()) return;

    int DIM = this->fReference->Dimension();
    int nstate = 0;
    if (fSubElements[0]->GetWeakForm()){
        nstate = fSubElements[0]->GetWeakForm()->NState();
    } else {
        nstate = this->fWeakForm->NState();
    }

    // second derivatives of the shape functions, when the mixed weak form asks for them
    const bool needsD2 = this->fWeakForm && this->fWeakForm->NeedsSecondDerivatives(this->fIntegData);
    for (int i = 0; i < fSubElements.size(); i++){
        auto &integdata = fSubElements[i]->IntegrationData();
        integdata.fNeedsD2Phi = needsD2;
        integdata.fNeedsDSol = true;
        if (fSubElements[i]->GetWeakForm()){
            nstate = fSubElements[i]->GetWeakForm()->NState();
        }
        integdata.fDSolDx.resize(nstate, DIM);
        integdata.fNeedsSol = true;
        integdata.fSol.resize(nstate);
    }
    
    int index = 0;
    
    int nsub = fSubElements.size();
    for (int i = 0; i < nsub; i++){
        fSubElements[i]->IntegrationData().fElementIndex = this->fIndex;
    }

    // Integration data of the sub-elements, as passed to the mixed weak form
    std::vector<IntPointData *> data(nsub);
    for (int i = 0; i < nsub; i++){
        data[i] = &fSubElements[i]->IntegrationData();
    }
    
    //The integration is always performed with basis in the first sub element.
    for(int it = 0; it < fSubElements[0]->getNumberOfIntegrationPoints(); it++){

        //Defines the integration points adimentional coordinates
        for (int k = 0; k < DIM; k++) {
            REAL coord = fSubElements[0]->IntegPointCoordinate(index,k);
            this->fIntegData.fAdimCoord[k] = coord;
            for (int i = 0; i < nsub; i++){
                fSubElements[i]->IntegrationData().fAdimCoord[k] = coord;
            }
        }

        //Returns the quadrature integration weight
        REAL weight = fSubElements[0]->IntegPointWeight(index);
        this->fIntegData.fWeight = weight;
        for (int i = 0; i < nsub; i++){
            fSubElements[i]->IntegrationData().fWeight = weight;
        }
            
        //Computes the jacobian matrix
        this->fReference->ComputeJacobian(this->fIntegData);
        for (int i = 0; i < nsub; i++){
            fSubElements[i]->IntegrationData().fA0 = this->fIntegData.fA0;
            fSubElements[i]->IntegrationData().fA0Inv = this->fIntegData.fA0Inv;
            fSubElements[i]->IntegrationData().fAxes0 = this->fIntegData.fAxes0;
            fSubElements[i]->IntegrationData().fJacA0 = this->fIntegData.fJacA0;
            fSubElements[i]->IntegrationData().fX = this->fIntegData.fX;

            //Computes spatial derivatives
            fSubElements[i]->ComputeSpatialDerivatives();
            fSubElements[i]->interpolateSolution();
            fSubElements[i]->interpolateSolDerivatives();
        }


        //Computes the element stiffness matrix and residual vector
        if (!this->fWeakForm){
            // No mixed weak form (e.g. boundary elements): each sub-element contributes with its
            // own weak form to its own block of the element matrix. The element dofs are those of
            // the sub-elements, in order (see MixedCompMesh::CreateMixedConnects), so the block of
            // sub-element i starts after the dofs of the previous ones.
            int offset = 0;
            for (int i = 0; i < nsub; i++){
                const int nloc = fSubElements[i]->NLocDOF();
                WeakForm *wf = fSubElements[i]->GetWeakForm();
                if (wf && nloc > 0){
                    thread_local MatrixDouble subStiffness;
                    thread_local VecDouble subRhs;
                    subStiffness.setZero(nloc, nloc);
                    subRhs.setZero(nloc);
                    wf->ComputeStiffness(index, fSubElements[i]->IntegrationData(), subStiffness);
                    wf->ComputeResidual(index, fSubElements[i]->IntegrationData(), subRhs);
                    jacobianNRMatrix.block(offset, offset, nloc, nloc) += subStiffness;
                    rhsVector.segment(offset, nloc) += subRhs;
                }
                offset += nloc;
            }
            
        } else {
            this->fWeakForm->ComputeStiffness(index, data, jacobianNRMatrix);
            this->fWeakForm->ComputeResidual(index, data, rhsVector); 
        }
        
        index++;        
    };  

    // std::cout << "Stiffness \n" << jacobianNRMatrix << std::endl;
    // std::cout << "Rhs \n" << rhsVector << std::endl;

    return;
};


//------------------------------------------------------------------------------
//-----------------------TRANSIENT NAVIER-STOKES PROBEM-------------------------
//------------------------------------------------------------------------------
void ElementMixed::ComputeElContribution(std::vector<MatrixDouble> &jacobianNRMatrix, std::vector<VecDouble> &rhsVector){
    PanicButton();
    if (!this->fWeakForm) return;

    int DIM = this->fReference->Dimension();
    
    this->fIntegData.fA0Inv.resize(DIM,DIM);
    this->fIntegData.fAdimCoord.resize(DIM);

    int index = 0;

    // for(int it = 0; it < this->fIntRule.NPoints(); it++){

    //     //Defines the integration points adimentional coordinates
    //     for (int k = 0; k < DIM; k++) this->fIntegData.fAdimCoord[k] = this->fIntRule.PointList(index,k);

    //     //Returns the quadrature integration weight
    //     this->fIntegData.fWeight = this->fIntRule.WeightList(index);

    //     //Computes the jacobian matrix
    //     this->fReference->ComputeJacobian(this->fIntegData);

    //     //Computes spatial derivatives
    //     this->ComputeSpatialDerivatives();
        
    //     //Computes the element diffusion/viscosity matrix
    //     this->fWeakForm->ComputeStiffness(index, this->fIntegData, jacobianNRMatrix);

    //     if (this->fIntegData.fNeedsSol) this->interpolateSolution();
    //     if (this->fIntegData.fNeedsDSol) this->interpolateSolDerivatives();
    //     if (this->fIntegData.fNeedsTimeDerivatives) this->interpolateSolDTimeDerivatives();
        
    //     //Computes the RHS vector
    //     this->fWeakForm->ComputeResidual(index, this->fIntegData, rhsVector); 

    //     index++;        
    // };  
    // // std::cout << "\nStiffness Element " << this->Index() << "\n" << jacobianNRMatrix[1];
    // // std::cout << "\nrhsVector Element " << this->Index() << "\n" << rhsVector[1];

    return;
};

void ElementMixed::ComputeError(VecDouble &errors){
    if (!this->fWeakForm) return;
    // Lower-dimensional (boundary) elements do not contribute to the error.
    if (this->Dimension() != this->Mesh()->Dimension()) return;
    if (!this->fWeakForm->GetExactSolution()){
        std::cout << "Exact solution not set for material " << this->fWeakForm->Id() << std::endl;
        PanicButton();
    }

    int DIM = this->fReference->Dimension();
    
    this->fIntegData.fA0Inv.resize(DIM,DIM);
    this->fIntegData.fAdimCoord.resize(DIM);

    int index = 0;
    int nsub = fSubElements.size();

    // Integration data of the sub-elements, as passed to the mixed weak form
    std::vector<IntPointData *> data(fSubElements.size());
    for (int i = 0; i < fSubElements.size(); i++){
        data[i] = &fSubElements[i]->IntegrationData();
    }

    for(int it = 0; it < fSubElements[0]->getNumberOfIntegrationPoints(); it++){

        //Defines the integration points adimentional coordinates
        for (int k = 0; k < DIM; k++) {
            REAL coord = fSubElements[0]->IntegPointCoordinate(index,k);
            this->fIntegData.fAdimCoord[k] = coord;
            for (int i = 0; i < nsub; i++){
                fSubElements[i]->IntegrationData().fAdimCoord[k] = coord;
            }
        }

        //Returns the quadrature integration weight
        REAL weight = fSubElements[0]->IntegPointWeight(index);
        this->fIntegData.fWeight = weight;
        for (int i = 0; i < nsub; i++){
            fSubElements[i]->IntegrationData().fWeight = weight;
        }
            
        //Computes the jacobian matrix
        this->fReference->ComputeJacobian(this->fIntegData);
        for (int i = 0; i < nsub; i++){
            fSubElements[i]->IntegrationData().fA0 = this->fIntegData.fA0;
            fSubElements[i]->IntegrationData().fA0Inv = this->fIntegData.fA0Inv;
            fSubElements[i]->IntegrationData().fAxes0 = this->fIntegData.fAxes0;
            fSubElements[i]->IntegrationData().fJacA0 = this->fIntegData.fJacA0;
            fSubElements[i]->IntegrationData().fX = this->fIntegData.fX;

            //Computes spatial derivatives
            fSubElements[i]->ComputeSpatialDerivatives();
            fSubElements[i]->interpolateSolution();
            fSubElements[i]->interpolateSolDerivatives();
        }
        
        //Computes the element error
        this->fWeakForm->ComputeError(data, errors); 

        index++;        
    };
    // std::cout << "\nErrors Element " << this->Index() << "\n" << errors;
    return;
};