#include "Stokes.h"

//Class constructor
Stokes::Stokes(int matid, int dim, REAL density, REAL viscosity) : WeakForm() {
    this->fMatId = matid;
    fDimension = dim;
    fNState = dim+1;
    fViscosity = viscosity;
    fDensity = density;
    this->fType = WeakFormType::kStokes;
};

//Stabilization parameters computation
void Stokes::GetStabilizationParameter(int &index, IntPointData &data) {
    int DIM = fDimension;
    int nphi = data.fPhi.size();
    REAL tSUGN1_ = 0.;
    REAL tSUGN2_ = 0.;
    REAL tSUGN3_ = 0.;
    REAL hRGN_ = 0.;
    REAL r[DIM] = {};
    REAL s[DIM] = {};
    REAL hUGN_ = 0.;
    const MatrixDouble &dphi_dx = data.fDPhiX0;
    tSUPG_ = 0.;  

    REAL u__[DIM] = {};
    REAL aux = 0.;
    REAL aux2 = 0.;

    for (int i = nphi; i--; ){
        REAL a1 = 0.;
        for (int j = DIM; j--; ){
            REAL ua = data.fSol(j);
            REAL uma = 0.;
            ua -= uma;
            u__[j] += ua * data.fPhi[i];
            a1 += ua*ua;
        }

        // a1 = std::sqrt(a1);
        for (int j = DIM; j--; ) r[j] += std::sqrt(a1) * dphi_dx(j,i);
    };


    for (int j = DIM; j--; ) aux += u__[j]*u__[j];
    REAL uNorm = std::sqrt(aux);

    // for (int i = fMesh->nElNodes; i--; ){
    //     for (int j = DIM; j--; ){
    //         r[j] += uNorm * dphi_dx[j][i];
    //     }
    // }

    for (int j = DIM; j--; ) aux2 += r[j]*r[j];
    REAL rNorm = std::sqrt(aux2);

    if(uNorm > 1.e-10){
        for (int j = DIM; j--; ) s[j] = u__[j] / uNorm;
    }else{
        for (int j = DIM; j--; ) s[j] = 1. / std::sqrt(2.);
    };

    if (rNorm >= 1.e-10){
        for (int j = DIM; j--; ) r[j] /= rNorm;
    }else{
        for (int j = DIM; j--; ) r[j] = 1. / std::sqrt(2.);
    };
    
    // element lengths (Tezduyar): h = 2 / sum_a |r . grad N_a|. The absolute value must be taken
    // for each shape function: |sum_a r . grad N_a| vanishes identically (partition of unity)
    for (int i = nphi; i--; ){
        REAL rr = 0., ss = 0.;
        for (int j = DIM; j--; ){
            rr += r[j] * dphi_dx(j,i);
            ss += s[j] * dphi_dx(j,i);
        }
        hRGN_ += std::fabs(rr);
        hUGN_ += std::fabs(ss);
    };

    if (hRGN_ >= 1.e-10){
        hRGN_ = 2. / hRGN_;
    }else{
        hRGN_ = 2. / 1.e-10;
    };

    if (hUGN_ >= 1.e-10){
        hUGN_ = 2. / hUGN_;
    }else{
        hUGN_ = 2. / 1.e-10;
    };    

    if (uNorm >= 1.e-10){
        tSUGN1_ = hUGN_ / (2. * uNorm);
    }else{
        tSUGN1_ = hUGN_ / 2.e-10;
    };
              
    tSUGN2_ =1e-1 ;//dTime_ / 2.;

    tSUGN3_ = hRGN_ * hRGN_ / (4. * fViscosity / fDensity);
   
    if (std::fabs(tSUGN1_) <= 1.e-10) tSUGN1_ = 1.e-10;
    if (std::fabs(tSUGN3_) <= 1.e-10) tSUGN3_ = 1.e-10;

    //if(model == false) std::cout << "SUPG " << tSUGN1_ << " " << tSUGN3_ << std::endl;
    //Computing tSUPG parameter
    tSUPG_ = 1. / std::sqrt(1. / (tSUGN1_ * tSUGN1_) + 
                       1. / (tSUGN2_ * tSUGN2_) + 
                       1. / (tSUGN3_ * tSUGN3_));
    //tSUPG_ = 0.;


    tPSPG_ = tSUPG_;
    tLSIC_ = tSUPG_ * uNorm * uNorm;
    // tSUPG_ = 0.;
    // tLSIC_ = 0.;

    return;
};

void Stokes::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    if (!data.fNeedsDSol || !data.fNeedsSol){
        data.fNeedsDSol = true;
        data.fDSolDx.resize(fNState,fDimension);
        data.fNeedsSol = true;
        data.fSol.resize(fNState);
    }
    int nphi = data.fPhi.size();

    int DIM = fDimension;
    const MatrixDouble &dphi_dx = data.fDPhiX0;
    GetStabilizationParameter(index, data);

    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];

    for (int i = nphi; i-- ; ){        
        REAL shapeFi = data.fPhi[i];
        for (int j = nphi; j-- ; ){
            
            REAL shapeFj = data.fPhi[j];

            for (int k = DIM; k--;  ){
                for (int l = DIM; l--; ){

                    //Diffusion matrix
                    REAL K = dphi_dx(l,i) * dphi_dx(k,j) * fViscosity;
                    if (k==l) for (int m = DIM; m--; ) K += dphi_dx(m,i) * dphi_dx(m,j)* fViscosity;

                    Stiffness((DIM+1)*i+k,(DIM+1)*j+l) += K * WJ;
                }
                //Gradient operator
                //Divergent operator
                REAL Q = dphi_dx(k,i) * shapeFj;

                Stiffness((DIM+1)*i+k,(DIM+1)*j+DIM) += -Q * WJ;
                Stiffness((DIM+1)*j+DIM,(DIM+1)*i+k) += Q * WJ;
            }
            //PSPG stabilization
            REAL Q = 0.;
            for (int m = DIM; m--; ) Q += dphi_dx(m,i) * dphi_dx(m,j) * tPSPG_ / fDensity;
            Stiffness((DIM+1)*j+DIM,(DIM+1)*i+DIM) += Q * WJ;
        };
    };
    
}

void Stokes::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){
    int nphi = data.fPhi.size();
    auto force = fForceFunction;
    int DIM = fDimension;

    VecDouble forcingF(DIM);
    forcingF.setZero();
    VecDouble x_ = data.fX;
    if (force) force(x_,forcingF);

    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    const MatrixDouble &dphi_dx = data.fDPhiX0;

    REAL divrU = 0.;
    for (int l=DIM; l--; ) divrU += data.fDSolDx(l,l);

    for (int i = nphi; i--; ){
        // std::cout << "Sol = " << this->Mesh()->NodeVec()[this->getConnectivity()[i]]->GetSolution(0) << std::endl;
        REAL shapeFi = data.fPhi[i];

        for (int k = DIM; k--; ){
            //Viscosity
            REAL K = 0.;
            for (int l=DIM; l--; ) K += dphi_dx(l,i) * data.fDSolDx(k,l) * fViscosity;
            for (int l=DIM; l--; ) K += dphi_dx(l,i) * data.fDSolDx(l,k) * fViscosity;

            //Pressure + SUPG
            REAL P = - (dphi_dx(k,i) * data.fSol[DIM]);

            //External force
            REAL F = (forcingF[k]) * shapeFi;
            
            Rhs[(DIM+1)*i+k] += (-K - P + F) * WJ;
        }

        // continuity + PSPG: (q, div u) + tau/rho (grad q, grad p - f) = 0. The stiffness holds
        // +tau/rho (grad q, grad p), so the body force enters the right hand side as
        // +tau/rho (grad q, f), i.e. with the minus sign inside Q
        REAL Q = divrU * shapeFi;
        for (int l=DIM; l--; ) Q += dphi_dx(l,i) * data.fDSolDx(DIM,l) * tPSPG_ / fDensity
                                  - dphi_dx(l,i) * (forcingF[l]/fDensity) * tPSPG_;

        Rhs[(DIM+1)*i+DIM] += -Q * WJ;
                            
    };

};

void Stokes::ComputeError(IntPointData &data, VecDouble &errors){
    // Same layout as MixedStokes: {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)}
    // (squared). The exact solution returns u = (velocity, pressure) and
    // gradU = (grad velocity; grad pressure), gradU(i,j) = du_i/dx_j.
    errors.resize(4);
    if (!fExactSol){
        std::cout << "Stokes::ComputeError: provide an exact solution." << std::endl;
        PanicButton();
    }
    const int DIM = fDimension;

    VecDouble uExact(DIM+1);
    MatrixDouble DuExact(DIM+1,DIM);
    uExact.setZero();
    DuExact.setZero();
    VecDouble x_ = data.fX;
    fExactSol(x_,uExact,DuExact);

    const REAL WJ = data.fWeight * data.fJacA0;
    REAL L2 = 0., semiH1 = 0., divh = 0., divEx = 0.;
    for (int i = 0; i < DIM; i++){
        L2 += (data.fSol[i]-uExact[i])*(data.fSol[i]-uExact[i]);
        divh += data.fDSolDx(i,i);
        divEx += DuExact(i,i);
        for (int j = 0; j < DIM; j++){
            const REAL d = data.fDSolDx(i,j)-DuExact(i,j);
            semiH1 += d*d;
        }
    }
    const REAL dp = data.fSol[DIM] - uExact[DIM];

    errors[0] += L2 * WJ;
    errors[1] += semiH1 * WJ;
    errors[2] += dp*dp * WJ;
    errors[3] += (divh-divEx)*(divh-divEx) * WJ;
}

int Stokes::VariableIndex(const std::string &name) const{
    if(!strcmp("Velocity",name.c_str()))           return 1;
    if(!strcmp("Pressure",name.c_str()))           return 2;
    
    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int Stokes::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
        return 3;
    case 2:
        return 1;

    default:
        PanicButton();
        return -1;
    }
};

void Stokes::Solution(IntPointData &data, int var, VecDouble &Sol){
    //Velocity
    if (var == 1){
        Sol[0] = data.fSol[0];
        Sol[1] = data.fSol[1];
        if (fDimension == 3) Sol[2] = data.fSol[2];
        return;
    };

    //Pressure
    if (var == 2){
        if (fDimension == 2){
            Sol[0] = data.fSol[2];
        } else if (fDimension == 3) {
            Sol[0] = data.fSol[3];
        }
        return;
    };
}