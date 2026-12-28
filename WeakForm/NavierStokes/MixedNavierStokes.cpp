#include "MixedNavierStokes.h"

MixedNavierStokes::MixedNavierStokes(int matid, int dim, REAL density, REAL viscosity) : MixedStokes(matid, dim, viscosity) {
    fConvectionDensity = density;
    this->fType = WeakFormType::kMixedNavierStokes;
}

MixedNavierStokes::Stabilization MixedNavierStokes::GetStabilization(const std::vector<IntPointData *> &data) const {
    Stabilization tau;
    if (!fSUPG && !fLSIC) return tau;

    const int DIM = fDimension;
    const REAL tiny = 1.e-10;
    const auto u = data[0]->fSol.head(DIM);
    const auto dphiP = data[1]->fDPhiX0.topRows(DIM);   // linear (vertex) functions: element lengths
    const REAL uNorm = u.norm();
    const REAL nu = fViscosity / fConvectionDensity;
    REAL invTau2 = 0.;   // 1/tau^2 = 1/tau1^2 + 1/tau2^2 + 1/tau3^2

    // advective length h_U = 2 / sum_a |s.grad N_a| (s = u/|u|) and tau1 = h_U / (2|u|)
    if (uNorm > tiny){
        const SmallVecR s = u / uNorm;
        const REAL sumS = (s.transpose() * dphiP).cwiseAbs().sum();
        if (sumS > tiny){
            const REAL hU = 2. / sumS / fVelocityOrder;
            const REAL tau1 = hU / (2. * uNorm);
            invTau2 += 1. / (tau1 * tau1);
        }
    }
    // viscous limit tau3 = h^2 / (12 nu), with the mean element length along the coordinate
    // directions h = 2 dim / sum_k sum_a |dN_a/dx_k| (as in Stokes::ComputeStabilization)
    const REAL sumAxes = dphiP.cwiseAbs().sum();
    const REAL hR = (sumAxes > tiny ? 2. * DIM / sumAxes : 2. / tiny) / fVelocityOrder;
    const REAL tau3 = std::max(hR * hR / (12. * nu), tiny);
    invTau2 += 1. / (tau3 * tau3);

    if (fStabilizationTimeScale > 0.) invTau2 += 1. / (fStabilizationTimeScale * fStabilizationTimeScale);

    const REAL tSUPG = 1. / std::sqrt(invTau2);
    if (fSUPG) tau.tSUPG = tSUPG;
    if (fLSIC) tau.tLSIC = tSUPG * uNorm * uNorm;
    return tau;
}
