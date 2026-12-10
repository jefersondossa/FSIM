#include "TransientElasticTruss.h"

TransientElasticTruss::TransientElasticTruss(int matid, int dim, REAL young, REAL area, REAL damp, REAL dens, REAL dt, TimeIntegScheme tscheme) : ElasticTruss(matid,dim,young,area) {
    fDamping = damp;
    fDensity = dens;
    fTimeStep = dt;
    fIntegScheme = tscheme;
    this->fType = WeakFormType::kTransientElasticTruss;
};


void TransientElasticTruss::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    int nphi = data.fPhi.size();

    switch (fIntegScheme)
    {       
    case ENewmark:
        {
            // Stiffness += K + c * Mass
            ElasticTruss::ComputeStiffness(index,data,Stiffness);
            const REAL c = (1./(fBeta*fTimeStep*fTimeStep) + fGamma*fDamping/(fBeta*fTimeStep));
            for (size_t i = 0; i < nphi; i++){
                for (size_t j = 0; j < nphi; j++){
                    const REAL mass = data.fPhi[i] * data.fPhi[j] *  WJ * fDensity * fArea;
                    for (int d = 0; d < fDimension; d++){
                        Stiffness(fDimension*i+d,fDimension*j+d) += c * mass;
                    }
                }
            }
        }
        break;
    
    default:
        PanicButton();
        break;
    }
}

// Linear Newmark scheme written for the total displacement at t_{n+1}
// (TransientAnalysis with linear = true: the connect solution is overwritten by
// the solution of the system):
//   (K + c M) u_{n+1} = F_{n+1} + M (u_n/(beta dt^2) + v_n/(beta dt) + (1/(2 beta)-1) a_n)
//                     + C (gamma/(beta dt) u_n + (gamma/beta-1) v_n + dt (gamma/(2 beta)-1) a_n),
// with M = rho A int(phi phi), C = damping * M and data.fSol = u_n at assembly time.
// The elastic internal force K u_{n+1} is on the left hand side, so it must not
// appear here.
void TransientElasticTruss::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){
    //External force F_{n+1}
    ElasticTruss::ComputeExternalForce(index,data,Rhs);
    
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index] * fArea;
    int nphi = data.fPhi.size();
    const VecDouble &vel = data.fDSolDt;
    const VecDouble &acel = data.fDSolDDt;
    const VecDouble &disp = data.fSol;

    for (size_t i = 0; i < nphi; i++){
        for (int d = 0; d < fDimension; d++){
            Rhs[fDimension*i+d] += (disp[d]/(fBeta * fTimeStep * fTimeStep) + 
                           vel[d]/(fBeta*fTimeStep) + 
                           (1./(2.*fBeta)-1.) * acel[d]) * data.fPhi[i] * fDensity * WJ +
                           (disp[d]*fGamma/(fBeta * fTimeStep) +
                           vel[d] * (fGamma/fBeta - 1.) +
                           acel[d] * fTimeStep * (fGamma/(2.*fBeta)-1.)) * data.fPhi[i] * fDensity * fDamping * WJ;
        }
    }
};

void TransientElasticTruss::ComputeError(IntPointData &data, VecDouble &errors){
    std::cout << "Not implemented yet\n";
    PanicButton();

}

int TransientElasticTruss::VariableIndex(const std::string &name) const{
    int var = ElasticTruss::VariableIndex(name);

    if (var != -1){
        return var;
    } else {
        if(!strcmp("Velocity",name.c_str()))           return 10;
        if(!strcmp("Acceleration",name.c_str()))       return 11;
    } 

    return -1;
    
};

int TransientElasticTruss::NSolutionVariables(int var) const{
    int nsol = ElasticTruss::NSolutionVariables(var);
    if (nsol != -1){
        return nsol;
    } else {
        if (var == 10 || var == 11) return 3;
    }
    return -1;

};

void TransientElasticTruss::Solution(IntPointData &data, int var, VecDouble &Sol) {

    ElasticTruss::Solution(data,var,Sol);

    //Velocity
    if (var == 10){
        for (int d = 0; d < 3; d++) Sol[d] = d < fDimension ? data.fDSolDt[d] : 0.;
        return;
    };
    //Acceleration
    if (var == 11){
        for (int d = 0; d < 3; d++) Sol[d] = d < fDimension ? data.fDSolDDt[d] : 0.;
        return;
    };
}; 

void TransientElasticTruss::UpdateTimeDerivatives(CompMesh *cmesh){

    switch (fIntegScheme){
    case ENewmark:
        {
            for (int inode = 0; inode < cmesh->NConnects(); inode++){
                //Update Acceleration
                auto acelPrev = cmesh->ConnectVec()[inode]->SolutionDDTime();
                auto velPrev = cmesh->ConnectVec()[inode]->SolutionDTime();
                auto posiPrev = cmesh->ConnectVec()[inode]->PrevSolution();
                auto posi = cmesh->ConnectVec()[inode]->Solution();
                VecDouble acelUpdated(fDimension), velUpdated(fDimension);
                
                //Update Acceleration
                acelUpdated = (posi-posiPrev)/(fBeta*fTimeStep*fTimeStep) - velPrev/(fBeta*fTimeStep) - acelPrev*(1./(2.*fBeta)-1.);

                // //Update Velocity                
                velUpdated = velPrev + fTimeStep*((1.-fGamma)*acelPrev + fGamma*acelUpdated);
                for (int d = 0; d < fDimension; d++){
                    cmesh->ConnectVec()[inode]->SetDSolutionDTime(d,velUpdated[d]);
                    cmesh->ConnectVec()[inode]->SetDSolutionDDTime(d,acelUpdated[d]);
                }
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
};