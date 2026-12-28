#include "TransientElasticity2D.h"

TransientElasticity2D::TransientElasticity2D(int matid, REAL young, REAL poisson, bool planes, REAL damp, REAL dens, REAL dt, TimeIntegScheme integscheme) : 
                        Elasticity2D(matid,young,poisson,planes) {
    fDamping = damp;
    fDensity = dens;
    fTimeStep = dt;
    fIntegScheme = integscheme;
    this->fType = WeakFormType::kTransientElasticity2D;
};


void TransientElasticity2D::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){

    //Static Stiffness
    Elasticity2D::ComputeStiffness(index,data,Stiffness);
    
    //Mass matrix
    int nphi = data.fPhi.size();
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    switch (fIntegScheme)
    {
    case ENewmark:
        {
            const REAL coef = (1./(fBeta*fTimeStep*fTimeStep) + fGamma*fDamping/(fBeta*fTimeStep));
            for (int i = 0; i < nphi; i++){
                for (int j = 0; j < nphi; j++){
                    const REAL mij = data.fPhi[i] * data.fPhi[j] *  WJ * fDensity;
                    Stiffness(2*i  ,2*j  ) += coef * mij;
                    Stiffness(2*i+1,2*j+1) += coef * mij;
                }
            }
        }
        break;
    
    default:
        PanicButton();
        break;
    }
    
}

void TransientElasticity2D::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){

    //Static Residual
    Elasticity2D::ComputeResidual(index,data,Rhs);

    const VecDouble &vel = data.fDSolDt;
    const VecDouble &acel = data.fDSolDDt;
    const VecDouble &disp = data.fSol;
    const VecDouble &dispPrev = data.fSolPrev;
    int nphi = data.fPhi.size();
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];

    for (size_t i = 0; i < nphi; i++){
        Rhs[2*i  ] += (disp[0]/(fBeta * fTimeStep * fTimeStep) + 
                       vel[0]/(fBeta*fTimeStep) + 
                       (1./(2.*fBeta)-1.) * acel[0]) * data.fPhi[i] * fDensity * WJ +
                       (disp[0]*fGamma/(fBeta * fTimeStep) +
                       vel[0] * (fGamma/fBeta - 1.) +
                       acel[0] * fTimeStep * (fGamma/(2.*fBeta)-1.)) * data.fPhi[i] * fDensity * fDamping * WJ;
        Rhs[2*i+1] += (disp[1]/(fBeta * fTimeStep * fTimeStep) + 
                       vel[1]/(fBeta*fTimeStep) + 
                       (1./(2.*fBeta)-1.) * acel[1]) * data.fPhi[i] * fDensity * WJ +
                       (disp[1]*fGamma/(fBeta * fTimeStep) +
                       vel[1] * (fGamma/fBeta - 1.) +
                       acel[1] * fTimeStep * (fGamma/(2.*fBeta)-1.)) * data.fPhi[i] * fDensity * fDamping * WJ;
    }
};

void TransientElasticity2D::ComputeError(IntPointData &data, VecDouble &errors){
    PanicButton();
}

int TransientElasticity2D::VariableIndex(const std::string &name) const{
    return Elasticity2D::VariableIndex(name);
};

int TransientElasticity2D::NSolutionVariables(int var) const{
    return Elasticity2D::NSolutionVariables(var);

};

void TransientElasticity2D::Solution(IntPointData &data, int var, VecDouble &Sol) {

    Elasticity2D::Solution(data,var,Sol);

}; 

void TransientElasticity2D::UpdateTimeDerivatives(CompMesh *cmesh){

    switch (fIntegScheme){
    case ENewmark:
        {
            for (int inode = 0; inode < cmesh->NConnects(); inode++){
                Connect *c = cmesh->ConnectVec()[inode];
                // all the values of the connect (nshape x nstate; none for a connect without
                // shape functions, e.g. the edges of the hierarchical elements of order 1)
                const VecDouble &disp = c->Solution();
                if (disp.size() == 0) continue;
                if (c->SolutionDTime().size() != disp.size()) c->AllocateTimeDerivatives();
                const VecDouble acelPrev = c->SolutionDDTime();
                const VecDouble velPrev = c->SolutionDTime();
                const VecDouble &dispPrev = c->PrevSolution();

                //Update Acceleration
                const VecDouble acelUpdated = (disp-dispPrev)/(fBeta*fTimeStep*fTimeStep) -
                                              velPrev/(fBeta*fTimeStep) -
                                              (1./(2.*fBeta) - 1.) * acelPrev;

                //Update Velocity
                c->SolutionDTime() = velPrev + (1.-fGamma)*fTimeStep*acelPrev + fGamma*fTimeStep*acelUpdated;
                c->SolutionDDTime() = acelUpdated;
            }
        }
        break;
    case EGeneralizedAlpha:
        // Nesse caso vai ser complicado porque o domínio /gradiente da função mudança
        // de configuração deve ser interpolada entre os passos anterior e atual
        /* code */
        break;
    
    default:
        PanicButton();
        break;
    }

}

