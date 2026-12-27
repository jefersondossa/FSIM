#include "MixedStokes.h"
#include <cstring>

MixedStokes::MixedStokes(int matid, int dim, REAL viscosity) : WeakForm() {
    if (dim != 2 && dim != 3){
        std::cerr << "Error: MixedStokes only supports 2D and 3D problems." << std::endl;
        PanicButton();
    }
    this->fMatId = matid;
    fDimension = dim;
    fNState = dim;   // velocity components
    fViscosity = viscosity;
    this->fType = WeakFormType::kMixedStokes;
}

void MixedStokes::ComputeStiffness(int &index, std::vector<IntPointData *> &data, MatrixDouble &Stiffness){
    const int DIM = fDimension;
    const REAL WJ = data[0]->fWeight * data[0]->fJacA0;
    const int nphiU = data[0]->fPhi.size();
    const int nphiP = data[1]->fPhi.size();
    const int ndofU = DIM*nphiU;
    const MatrixDouble &dphiU = data[0]->fDPhiX0.topRows(DIM);
    const VecDouble &phiP = data[1]->fPhi;

    // Viscous block: mu ((grad u + grad u^T), grad v); velocity dof (i,k) = DIM*i + k
    //   K(ik,jl) = mu ( dphi_i/dx_l dphi_j/dx_k + delta_kl grad phi_i . grad phi_j )
    const MatrixDouble lap = (fViscosity * WJ) * (dphiU.transpose() * dphiU);   // nphiU x nphiU
    for (int i = 0; i < nphiU; i++){
        for (int j = 0; j < nphiU; j++){
            for (int k = 0; k < DIM; k++){
                Stiffness(DIM*i+k, DIM*j+k) += lap(i,j);
                for (int l = 0; l < DIM; l++){
                    Stiffness(DIM*i+k, DIM*j+l) += fViscosity * WJ * dphiU(l,i) * dphiU(k,j);
                }
            }
        }
    }

    // Pressure coupling: -(p, div v) in the momentum rows and -(q, div u) in the continuity
    // rows (symmetric saddle point matrix)
    for (int i = 0; i < nphiU; i++){
        for (int k = 0; k < DIM; k++){
            const REAL divWJ = dphiU(k,i) * WJ;
            for (int m = 0; m < nphiP; m++){
                const REAL B = -divWJ * phiP[m];
                Stiffness(DIM*i+k, ndofU+m) += B;
                Stiffness(ndofU+m, DIM*i+k) += B;
            }
        }
    }
}

void MixedStokes::ComputeResidual(int &index, std::vector<IntPointData *> &data, VecDouble &Rhs){
    const int DIM = fDimension;
    const int nphiU = data[0]->fPhi.size();
    const REAL WJ = data[0]->fWeight * data[0]->fJacA0;

    VecDouble forcingF(3);
    forcingF.setZero();
    VecDouble x_ = data[0]->fX;
    if (fForceFunction) fForceFunction(x_,forcingF);

    // Body force (f, v)
    for (int i = 0; i < nphiU; i++){
        const REAL phiWJ = data[0]->fPhi[i] * WJ;
        for (int k = 0; k < DIM; k++) Rhs[DIM*i+k] += forcingF[k] * phiWJ;
    }
}

void MixedStokes::ComputeError(std::vector<IntPointData *> &data, VecDouble &errors){
    errors.resize(4);
    if (!fExactSol){
        std::cout << "MixedStokes::ComputeError: provide an exact solution." << std::endl;
        PanicButton();
    }
    const int DIM = fDimension;

    VecDouble uExact(DIM+1);
    MatrixDouble DuExact(DIM+1,DIM);
    uExact.setZero();
    DuExact.setZero();
    VecDouble x_ = data[0]->fX;
    fExactSol(x_,uExact,DuExact);

    const REAL WJ = data[0]->fWeight * data[0]->fJacA0;
    const VecDouble &uh = data[0]->fSol;
    const MatrixDouble &duh = data[0]->fDSolDx;

    REAL L2 = 0., semiH1 = 0., divh = 0., divEx = 0.;
    for (int i = 0; i < DIM; i++){
        L2 += (uh[i]-uExact[i])*(uh[i]-uExact[i]);
        divh += duh(i,i);
        divEx += DuExact(i,i);
        for (int j = 0; j < DIM; j++) semiH1 += (duh(i,j)-DuExact(i,j))*(duh(i,j)-DuExact(i,j));
    }
    const REAL dp = data[1]->fSol[0] - uExact[DIM];

    errors[0] += L2 * WJ;                          // L2 velocity
    errors[1] += semiH1 * WJ;                      // H1 seminorm velocity
    errors[2] += dp*dp * WJ;                       // L2 pressure
    errors[3] += (divh-divEx)*(divh-divEx) * WJ;   // L2 div(velocity)
}

int MixedStokes::VariableIndex(const std::string &name) const{
    if(!strcmp("Velocity",name.c_str()))      return 1;
    if(!strcmp("Pressure",name.c_str()))      return 2;
    if(!strcmp("ExactVelocity",name.c_str())) return 3;
    if(!strcmp("ExactPressure",name.c_str())) return 4;
    std::cout << "MixedStokes: post process variable " << name << " not implemented\n";
    PanicButton();
    return -1;
}

int MixedStokes::NSolutionVariables(int var) const{
    switch (var){
    case 1:
    case 3:
        return 3;
    case 2:
    case 4:
        return 1;
    default:
        PanicButton();
        return -1;
    }
}

void MixedStokes::Solution(std::vector<IntPointData *> &data, int var, VecDouble &Sol){
    Sol.setZero();
    const int DIM = fDimension;
    if (var == 1){
        for (int i = 0; i < DIM; i++) Sol[i] = data[0]->fSol[i];
        return;
    }
    if (var == 2){
        Sol[0] = data[1]->fSol[0];
        return;
    }
    if (!fExactSol) return;
    VecDouble uExact(DIM+1);
    MatrixDouble DuExact(DIM+1,DIM);
    uExact.setZero();
    DuExact.setZero();
    VecDouble x_ = data[0]->fX;
    fExactSol(x_,uExact,DuExact);
    if (var == 3){
        for (int i = 0; i < DIM; i++) Sol[i] = uExact[i];
        return;
    }
    if (var == 4){
        Sol[0] = uExact[DIM];
        return;
    }
}
