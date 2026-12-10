#include "L2Projection.h"

L2Projection::L2Projection(int matid, int dim, BoundaryConditionType bctype, MatrixDouble &val1, VecDouble &val2) : WeakForm() {
    this->fDimension = dim;
    this->fMatId = matid;
    fNState = val2.size();
    BCType = bctype;
    BCVal1 = val1;
    BCVal2 = val2;
    this->fType = WeakFormType::kL2Projection;
};

void L2Projection::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    if (!data.fNeedsSol){
        data.fNeedsSol = true;
        data.fSol.resize(fNState);
    }
    REAL WJ = data.fWeight * data.fJacA0 * WeakForm::fBigNumber;
    int nphi = data.fPhi.size();

    switch (BCType)
    {
    case BoundaryConditionType::kDirichlet: // Dirichlet
        for (int i = 0; i < nphi; i++){
            for (int j = 0; j < nphi; j++){
                for (int istate = 0; istate < fNState; istate++){
                    Stiffness(fNState*i+istate,fNState*j+istate) +=  WJ * data.fPhi[i] * data.fPhi[j];
                }
            }
        }
        break;
    case BoundaryConditionType::kNeumann:
        break;
    case BoundaryConditionType::kDirectionalHomogeneousDirichlet: // Directional Null Dirichlet - displacement is set to null in the non-null vector component direction
    case BoundaryConditionType::kDirectionalNonHomogeneousDirichlet: // Directional NonHomogeneous Dirichlet - displacement is prescribed in the non-null vector component direction
        // Same (consistent) penalty mass matrix as kDirichlet, restricted to the constrained
        // directions. A non-null BCVal2 entry only flags the direction: it does not scale the
        // penalty, and the constraint does not depend on the prescribed value.
        for (int i = 0; i < nphi; i++){
            for (int j = 0; j < nphi; j++){
                for (int istate = 0; istate < fNState; istate++){
                    if (BCVal2[istate] == 0.) continue;
                    Stiffness(fNState*i+istate,fNState*j+istate) += WJ * data.fPhi[i] * data.fPhi[j];
                }
            }
        }
        break;
    
    default:
        std::cout << "BC Type not implemented \n" ;
        PanicButton();
        break;
    }
   
}

void L2Projection::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){

    REAL WJ = data.fWeight * data.fJacA0;
    int nphi = data.fPhi.size();

    // Prescribed value: BCVal2, or the exact solution when it is provided
    MatrixDouble deriv(data.fX.size(), fNState);
    deriv.setZero();
    VecDouble result = BCVal2;
    
    if(this->fExactSol)
    {
        fExactSol(data.fX, result, deriv);
    }
    result -= data.fSol;

    switch (BCType)
    {
    case BoundaryConditionType::kDirichlet: // Dirichlet in all state variables
        for (int i = 0; i < nphi; i++){
            for (int istate = 0; istate < fNState; istate++){
                Rhs(fNState*i+istate) +=  WeakForm::fBigNumber * WJ * data.fPhi[i] * result[istate];
            }
        }
        break;
    case BoundaryConditionType::kNeumann: // Neumann in all state variables
    {
        // Applied flux/traction: the constant value BCVal2 unless a forcing function is
        // provided; the (static) forcing function and the transient forcing function are
        // added together when both are set.
        const int nsize = std::max(fNState, 3);
        VecDouble traction(nsize);
        traction.setZero();
        if (fForceFunction || fForceFunctionTransient){
            VecDouble x_ = data.fX;
            if (fForceFunction){
                VecDouble forcingF(nsize);
                forcingF.setZero();
                fForceFunction(x_,forcingF);
                traction += forcingF;
            }
            if (fForceFunctionTransient){
                VecDouble forcingFT(nsize);
                forcingFT.setZero();
                REAL time = fTimeInstant * fTimeStep;
                fForceFunctionTransient(x_, time, forcingFT);
                traction += forcingFT;
            }
        } else {
            traction.head(fNState) = BCVal2;
        }
        for (int i = 0; i < nphi; i++){
            for (int istate = 0; istate < fNState; istate++){
                Rhs(fNState*i+istate) +=  WJ * data.fPhi[i] * traction[istate];
            }
        }
    }
        break;
    case BoundaryConditionType::kDirectionalHomogeneousDirichlet:
        // Prescribed value is zero in the constrained directions
        for (int i = 0; i < nphi; i++){
            for (int istate = 0; istate < fNState; istate++){
                if (BCVal2[istate] == 0.) continue;
                Rhs(fNState*i+istate) -=  WeakForm::fBigNumber * WJ * data.fPhi[i] * data.fSol[istate];
            }
        }
        break;
    
    case BoundaryConditionType::kDirectionalNonHomogeneousDirichlet:
        for (int i = 0; i < nphi; i++){
            for (int istate = 0; istate < fNState; istate++){
                if (BCVal2[istate] == 0.) continue;
                Rhs(fNState*i+istate) +=  WeakForm::fBigNumber * WJ * data.fPhi[i] * result[istate];
            }
        }
        break;
    default:
        std::cout << "BC Type not implemented \n" ;
        PanicButton();
        break;
    }
};

void L2Projection::ComputeError(IntPointData &data, VecDouble &errors){

}



int L2Projection::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Solution",name.c_str()))        return 1;
    if(!strcmp("DerivativeX",name.c_str()))      return 2;
    if(!strcmp("DerivativeY",name.c_str()))      return 3;
    if(!strcmp("DerivativeZ",name.c_str()))      return 4;
    if(!strcmp("Material",name.c_str()))         return 100;
    
    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int L2Projection::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
    case 2:
    case 3:
    case 4:
    case 100:
        return 1;

    default:
        PanicButton();
        return -1;
    }
};

void L2Projection::Solution(IntPointData &data, int var, VecDouble &Sol) {

    if (var == 100){
        Sol[0] = fMatId;
        return;
    };

    //Solution
    if (var == 1){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fSol[i];
        }
        return;
    };

    //Derivative X
    if (var == 2){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fDSolDx(0,i);
        }
        return;
    };
    //Derivative Y
    if (var == 3){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fDSolDx(1,i);
        }
        return;
    };
    //Derivative Z
    if (var == 4){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fDSolDx(2,i);
        }
        return;
    };

}; 