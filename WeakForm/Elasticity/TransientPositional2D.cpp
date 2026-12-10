#include "TransientPositional2D.h"

TransientPositional2D::TransientPositional2D(int matid, REAL young, REAL poisson, bool planes, REAL damp, REAL dens, REAL dt, TimeIntegScheme integscheme) : 
                        ElasticityPositional2D(matid,young,poisson,1.,planes) {
    fDamping = damp;
    fDensity = dens;
    fTimeStep = dt;
    fIntegScheme = integscheme;
    this->fType = WeakFormType::kTransientPositional2D;
};

void TransientPositional2D::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    ElasticityPositional2D::ComputeStiffness(index,data,Stiffness);

    int nphi = data.fPhi.size();
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    
    REAL initLenght = 2.*data.fJacA0;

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
        break;
    }

}

void TransientPositional2D::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){

    ElasticityPositional2D::ComputeResidual(index,data,Rhs);

    int nphi = data.fPhi.size();
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    
    const VecDouble &vel = data.fDSolDt;
    const VecDouble &acel = data.fDSolDDt;
    const VecDouble &disp = data.fSol;
    const VecDouble &dispPrev = data.fSolPrev;

    // Newton residual convention (see ElasticityPositional2D): Rhs = F_ext - F_int - M a_{n+1} - C v_{n+1},
    // tangent = K + M/(beta dt^2) + C gamma/(beta dt), with mass-proportional damping C = fDamping * M.
    // Newmark: a_{n+1} = (y - y_n)/(beta dt^2) - v_n/(beta dt) - (1/(2 beta) - 1) a_n
    //          v_{n+1} = v_n + dt [(1 - gamma) a_n + gamma a_{n+1}]
    auto qs = dispPrev/(fBeta*fTimeStep*fTimeStep) + vel/(fBeta*fTimeStep) +
                    (1./(2.*fBeta) - 1.) * acel;
                    
    for (size_t i = 0; i < nphi; i++){
        Rhs[2*i  ] -= (disp[0]/(fBeta * fTimeStep * fTimeStep) -qs[0]) * data.fPhi[i] * fDensity * WJ;
        Rhs[2*i+1] -= (disp[1]/(fBeta * fTimeStep * fTimeStep) -qs[1]) * data.fPhi[i] * fDensity * WJ;
    }

    // Damping force C v_{n+1}: its derivative gamma*fDamping/(beta dt) * M is already in the tangent
    if (fDamping != 0.){
        for (int k = 0; k < 2; k++){
            const REAL acelNew = (disp[k]-dispPrev[k])/(fBeta*fTimeStep*fTimeStep) - vel[k]/(fBeta*fTimeStep)
                                 - (1./(2.*fBeta) - 1.) * acel[k];
            const REAL velNew = vel[k] + fTimeStep * ((1.-fGamma) * acel[k] + fGamma * acelNew);
            for (int i = 0; i < nphi; i++){
                Rhs[2*i+k] -= velNew * data.fPhi[i] * fDensity * fDamping * WJ;
            }
        }
    }
};

void TransientPositional2D::ComputeError(IntPointData &data, VecDouble &errors){
    std::cout << "Not implemented yet\n";
    PanicButton();

}

int TransientPositional2D::VariableIndex(const std::string &name) const{
    
    return ElasticityPositional2D::VariableIndex(name);
};

int TransientPositional2D::NSolutionVariables(int var) const{
    return ElasticityPositional2D::NSolutionVariables(var);
};

void TransientPositional2D::Solution(IntPointData &data, int var, VecDouble &Sol) {

    ElasticityPositional2D::Solution(data,var,Sol);

}; 


void TransientPositional2D::UpdateTimeDerivatives(CompMesh *cmesh){

    switch (fIntegScheme){
    case ENewmark:
        {
            for (int inode = 0; inode < cmesh->NConnects(); inode++){
                //Update Acceleration
                auto acelPrev = cmesh->ConnectVec()[inode]->SolutionDDTime();
                auto velPrev = cmesh->ConnectVec()[inode]->SolutionDTime();
                auto dispPrev = cmesh->ConnectVec()[inode]->PrevSolution();
                auto disp = cmesh->ConnectVec()[inode]->Solution();
                VecDouble acelUpdated(2), velUpdated(2);
                acelUpdated = (disp-dispPrev)/(fBeta*fTimeStep*fTimeStep) -
                                velPrev/(fBeta*fTimeStep) -
                                (1./(2.*fBeta) - 1.) * acelPrev; 

                //Update Velocity
                velUpdated = velPrev + (1.-fGamma)*fTimeStep*acelPrev + fGamma*fTimeStep*acelUpdated;

                cmesh->ConnectVec()[inode]->SetDSolutionDTime(0,velUpdated[0]);
                cmesh->ConnectVec()[inode]->SetDSolutionDTime(1,velUpdated[1]);

                cmesh->ConnectVec()[inode]->SetDSolutionDDTime(0,acelUpdated[0]);
                cmesh->ConnectVec()[inode]->SetDSolutionDDTime(1,acelUpdated[1]);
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

