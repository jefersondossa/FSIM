#include "MixedStokes.h"
#include <cstring>

namespace {
// Mixed (Navier-)Stokes kernels, unrolled for the dimension. Local dofs: velocity (i,k) = DIM*i + k,
// then the pressure dofs. rho = 0 gives the Stokes problem. Optional stabilization (only with the
// convective term): SUPG tS ((u.grad) v, r), r = rho (u.grad) u + grad p - f the strong momentum
// residual (with the viscous term -mu div(grad u + grad u^T) when the second derivatives of the
// shape functions d2phiU are given, i.e. d2phiU != nullptr), and LSIC rho tL (div v, div u).
template<int DIM>
void MixedStiffness(const VecDouble &phiU, const MatrixDouble &dphiU, const VecDouble &phiP, const MatrixDouble &dphiP,
                    REAL mu, REAL rho, REAL tS, REAL tL, const VecDouble &u, const MatrixDouble &gradU,
                    const SmallVecR &r, const MatrixDouble *d2phiU, REAL WJ, MatrixDouble &Stiffness){
    const int nphiU = phiU.size(), nphiP = phiP.size(), ndofU = DIM*nphiU;
    const Eigen::Index ld = Stiffness.outerStride();
    REAL *S = Stiffness.data();
    const bool conv = rho != 0.;
    const REAL cVisc = mu * WJ, cConv = rho * WJ;
    const bool supg = conv && tS != 0., lsic = conv && tL != 0.;
    const REAL cLSIC = rho * tL * WJ, cSUPG = tS * WJ;

    thread_local VecDouble w;   // u.grad phi_j
    w.setZero(nphiU);
    REAL Dkl[DIM][DIM] = {}, rk[DIM] = {};
    if (supg) for (int k = 0; k < DIM; k++) rk[k] = cSUPG * r[k];
    if (conv){
        for (int j = 0; j < nphiU; j++){
            REAL v = 0.;
            for (int m = 0; m < DIM; m++) v += u[m] * dphiU(m,j);
            w[j] = v;
        }
        for (int k = 0; k < DIM; k++) for (int l = 0; l < DIM; l++) Dkl[k][l] = cConv * gradU(k,l);
    }

    // velocity block: mu ((grad du + grad du^T), grad v) + rho ((u.grad) du + (du.grad) u, v)
    //   K(ik,jl) = mu (dphi_i/dx_l dphi_j/dx_k + delta_kl grad phi_i . grad phi_j)
    //            + rho z_i (delta_kl u.grad phi_j + phi_j du_k/dx_l)       (z_i = phi_i + tS u.grad phi_i)
    //            + tS r_k phi_j dphi_i/dx_l                               (derivative of the SUPG weight)
    //            + rho tL dphi_i/dx_k dphi_j/dx_l                         (LSIC)
    for (int j = 0; j < nphiU; j++){
        REAL dj[DIM];
        for (int m = 0; m < DIM; m++) dj[m] = dphiU(m,j);
        const REAL phj = phiU[j], cwj = cConv * w[j];
        REAL *colBase = S + (Eigen::Index)(DIM*j)*ld;
        for (int i = 0; i < nphiU; i++){
            REAL di[DIM];
            for (int m = 0; m < DIM; m++) di[m] = dphiU(m,i);
            REAL g = 0.;
            for (int m = 0; m < DIM; m++) g += di[m] * dj[m];
            const REAL zi = phiU[i] + (supg ? tS * w[i] : 0.);
            const REAL diag = cVisc * g + (conv ? zi * cwj : 0.);
            const REAL pij = zi * phj;
            // SUPG derivative of the viscous term of r: dr_k/du_jl = -mu (delta_kl lap phi_j + d2phi_j/dx_l dx_k)
            const bool visc = supg && d2phiU;
            REAL lapj = 0.;
            if (visc) for (int m = 0; m < DIM; m++) lapj += (*d2phiU)(m*DIM+m, j);
            const REAL cwv = visc ? -mu * cSUPG * w[i] : 0.;
            for (int l = 0; l < DIM; l++){
                REAL *col = colBase + l*ld + DIM*i;
                for (int k = 0; k < DIM; k++){
                    REAL v = cVisc * di[l] * dj[k];
                    if (conv) v += Dkl[k][l] * pij;
                    if (supg) v += rk[k] * di[l] * phj;
                    if (lsic) v += cLSIC * di[k] * dj[l];
                    if (visc) v += cwv * ((k == l ? lapj : 0.) + (*d2phiU)(l*DIM+k, j));
                    if (k == l) v += diag;
                    col[k] += v;
                }
            }
        }
    }

    // pressure coupling: -(p, div v) in the momentum rows and -(q, div u) in the continuity
    // rows (symmetric saddle point matrix), plus the SUPG term tS (u.grad v, grad p)
    for (int m = 0; m < nphiP; m++){
        const REAL pm = WJ * phiP[m];
        REAL *colB = S + (Eigen::Index)(ndofU+m)*ld;    // column of the pressure dof m
        for (int i = 0; i < nphiU; i++){
            for (int k = 0; k < DIM; k++){
                const REAL B = -pm * dphiU(k,i);
                colB[DIM*i+k] += B;
                S[(ndofU+m) + (Eigen::Index)(DIM*i+k)*ld] += B;
                if (supg) colB[DIM*i+k] += cSUPG * w[i] * dphiP(k,m);
            }
        }
    }
}

template<int DIM>
void MixedResidual(const VecDouble &phiU, const MatrixDouble &dphiU, const VecDouble &phiP, REAL mu, REAL rho,
                   REAL tS, REAL tL, const VecDouble &u, const MatrixDouble &gradU, REAL p, const SmallVecR &r,
                   const SmallVecR &force, REAL WJ, VecDouble &Rhs){
    const int nphiU = phiU.size(), nphiP = phiP.size();
    REAL divU = 0.;
    for (int k = 0; k < DIM; k++) divU += gradU(k,k);
    // body force - convection (b) and stress (sigma)
    REAL b[DIM], sigma[DIM][DIM];
    for (int k = 0; k < DIM; k++){
        REAL cu = 0.;
        for (int l = 0; l < DIM; l++) cu += gradU(k,l) * u[l];
        b[k] = (force[k] - rho * cu) * WJ;
        for (int l = 0; l < DIM; l++) sigma[k][l] = mu * (gradU(k,l) + gradU(l,k)) * WJ;
        sigma[k][k] -= p * WJ;
        if (rho != 0.) sigma[k][k] += rho * tL * divU * WJ;      // LSIC
    }
    const bool supg = rho != 0. && tS != 0.;
    // momentum: (f - rho (u.grad) u, v) - (sigma, grad v) - tS (u.grad v, r)
    REAL *R = Rhs.data();
    for (int i = 0; i < nphiU; i++){
        const REAL phi_i = phiU[i];
        REAL di[DIM];
        for (int l = 0; l < DIM; l++) di[l] = dphiU(l,i);
        REAL wi = 0.;
        if (supg) for (int l = 0; l < DIM; l++) wi += u[l] * di[l];
        for (int k = 0; k < DIM; k++){
            REAL v = b[k] * phi_i;
            for (int l = 0; l < DIM; l++) v -= sigma[k][l] * di[l];
            if (supg) v -= tS * WJ * wi * r[k];
            R[DIM*i+k] += v;
        }
    }
    // continuity: (q, div u)
    R += DIM*nphiU;
    for (int m = 0; m < nphiP; m++) R[m] += divU * WJ * phiP[m];
}
} // namespace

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

REAL MixedStokes::IntegrationWeight(int index, const IntPointData &data) const {
    const REAL wf = data.fWeightFunction.size() > index ? data.fWeightFunction[index] : 1.;
    return data.fWeight * data.fJacA0 * wf;
}

MixedStokes::Stabilization MixedStokes::GetStabilization(const std::vector<IntPointData *> &data) const {
    return Stabilization();
}

SmallVecR MixedStokes::StrongMomentumResidual(const std::vector<IntPointData *> &data, const SmallVecR &force) const {
    // r = rho (u.grad) u + grad p - f - mu div(grad u + grad u^T); the viscous term is included
    // only when the second derivatives are available (NeedsSecondDerivatives)
    const int DIM = fDimension;
    const auto u = data[0]->fSol.head(DIM);
    const auto gradU = data[0]->fDSolDx.topLeftCorner(DIM,DIM);
    SmallVecR r = fConvectionDensity * (gradU * u) - force;
    r += data[1]->fDSolDx.row(0).head(DIM).transpose();
    if (data[0]->fNeedsD2Phi){
        // div(grad u + grad u^T)_k = sum_l d2u_k/dx_l dx_l + d2u_l/dx_l dx_k
        const MatrixDouble &D2U = data[0]->fD2SolDx;
        for (int k = 0; k < DIM; k++){
            REAL v = 0.;
            for (int l = 0; l < DIM; l++) v += D2U(k, l*DIM+l) + D2U(l, l*DIM+k);
            r[k] -= fViscosity * v;
        }
    }
    return r;
}

void MixedStokes::ComputeStiffness(int &index, std::vector<IntPointData *> &data, MatrixDouble &Stiffness){
    const REAL WJ = IntegrationWeight(index, *data[0]);
    const Stabilization tau = GetStabilization(data);
    SmallVecR r = SmallVecR::Zero(fDimension);
    if (tau.tSUPG != 0.){
        SmallVecR force(fDimension);
        ComputeForce(*data[0], force);
        r = StrongMomentumResidual(data, force);
    }
    const MatrixDouble *d2phi = data[0]->fNeedsD2Phi ? &data[0]->fD2PhiX0 : nullptr;
    if (fDimension == 2){
        MixedStiffness<2>(data[0]->fPhi, data[0]->fDPhiX0, data[1]->fPhi, data[1]->fDPhiX0, fViscosity, fConvectionDensity,
                          tau.tSUPG, tau.tLSIC, data[0]->fSol, data[0]->fDSolDx, r, d2phi, WJ, Stiffness);
    } else {
        MixedStiffness<3>(data[0]->fPhi, data[0]->fDPhiX0, data[1]->fPhi, data[1]->fDPhiX0, fViscosity, fConvectionDensity,
                          tau.tSUPG, tau.tLSIC, data[0]->fSol, data[0]->fDSolDx, r, d2phi, WJ, Stiffness);
    }
}

void MixedStokes::ComputeResidual(int &index, std::vector<IntPointData *> &data, VecDouble &Rhs){
    // Residual R = F - K U (the right hand side when U = 0): it is also the Newton residual
    const REAL WJ = IntegrationWeight(index, *data[0]);
    const Stabilization tau = GetStabilization(data);
    SmallVecR force(fDimension);
    ComputeForce(*data[0], force);
    SmallVecR r = SmallVecR::Zero(fDimension);
    if (tau.tSUPG != 0.) r = StrongMomentumResidual(data, force);
    const REAL p = data[1]->fSol[0];
    if (fDimension == 2){
        MixedResidual<2>(data[0]->fPhi, data[0]->fDPhiX0, data[1]->fPhi, fViscosity, fConvectionDensity,
                         tau.tSUPG, tau.tLSIC, data[0]->fSol, data[0]->fDSolDx, p, r, force, WJ, Rhs);
    } else {
        MixedResidual<3>(data[0]->fPhi, data[0]->fDPhiX0, data[1]->fPhi, fViscosity, fConvectionDensity,
                         tau.tSUPG, tau.tLSIC, data[0]->fSol, data[0]->fDSolDx, p, r, force, WJ, Rhs);
    }
}

void MixedStokes::ComputeForce(const IntPointData &data, SmallVecR &force) const {
    force.setZero(fDimension);
    if (!fForceFunction) return;
    thread_local VecDouble forcingF;
    forcingF.setZero(std::max(fDimension,3));
    fForceFunction(data.fX, forcingF);
    force = forcingF.head(fDimension);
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
