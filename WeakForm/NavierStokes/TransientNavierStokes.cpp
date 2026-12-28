#include "TransientNavierStokes.h"
#include <cstring>

TransientNavierStokes::TransientNavierStokes(int matid, int dim, REAL density, REAL viscosity, REAL dTime, REAL specRadius) : NavierStokes(matid,dim,density,viscosity) {
    fTimeStep = dTime;
    fIntegScheme = EGeneralizedAlpha;
    fSpectralRadius = specRadius;
    fAlphaF = 1. / (1. + specRadius);
    fAlphaM = 0.5 * (3. - specRadius)/(1. + specRadius);
    fGamma = 0.5 + fAlphaM - fAlphaF;
    this->fType = WeakFormType::kTransientNavierStokes;
};

TransientNavierStokes::StabilizationParameters TransientNavierStokes::GetStabilizationParameter(const IntPointData &data, const PointState &state) const {
    return ComputeStabilization(data, state, fTimeStep / 2.);
}

void TransientNavierStokes::ComputePointState(IntPointData &data, PointState &state) const {
    const int DIM = fDimension;
    if (data.fSolPrev.size() < DIM+1 || data.fDSolDxPrev.rows() < DIM+1 || data.fDSolDt.size() < DIM){
        std::cout << "TransientNavierStokes: the previous solution and the acceleration must be interpolated (use transient elements)\n";
        PanicButton();
    }

    // velocity and velocity gradient at t_{n+alpha_f}
    state.adv = fAlphaF * data.fSol.head(DIM) + (1. - fAlphaF) * data.fSolPrev.head(DIM);
    state.gradU = fAlphaF * data.fDSolDx.topLeftCorner(DIM,DIM) + (1. - fAlphaF) * data.fDSolDxPrev.topLeftCorner(DIM,DIM);

    // pressure at t_{n+1}
    state.p = data.fSol[DIM];
    state.gradP = data.fDSolDx.row(DIM).head(DIM).transpose();

    // acceleration at t_{n+alpha_m} (data.fDSolDt holds a_n, updated only at the end of each time step):
    //   a_{n+1} = (u_{n+1} - u_n)/(gamma dt) + (gamma - 1)/gamma a_n   (as in UpdateTimeDerivatives)
    //   a_{n+alpha_m} = a_n + alpha_m (a_{n+1} - a_n)
    state.acc.resize(DIM);
    for (int k = 0; k < DIM; k++){
        const REAL an = data.fDSolDt[k];
        const REAL an1 = (data.fSol[k] - data.fSolPrev[k]) / (fGamma * fTimeStep) + an * (fGamma - 1.) / fGamma;
        state.acc[k] = an + fAlphaM * (an1 - an);
    }

    // body force per unit mass (static and transient forcing functions are added together)
    thread_local VecDouble forcingF, forcingFT;
    forcingF.setZero(std::max(DIM,3));
    if (fForceFunction) fForceFunction(data.fX, forcingF);
    if (fForceFunctionTransient){
        forcingFT.setZero(std::max(DIM,3));
        REAL time = fTimeInstant * fTimeStep;
        fForceFunctionTransient(data.fX, time, forcingFT);
        forcingF += forcingFT;
    }
    state.force = fDensity * forcingF.head(DIM);

    // derivatives w.r.t. the unknown u_{n+1}
    state.alphaF = fAlphaF;
    state.massCoef = fAlphaM / (fGamma * fTimeStep);
    state.convection = true;

    // viscous term of the strong residual at t_{n+alpha_f}
    state.secondDerivatives = data.fNeedsD2Phi;
    if (state.secondDerivatives){
        if (data.fD2SolDxPrev.rows() < DIM){
            std::cout << "TransientNavierStokes: the second derivatives of the previous solution are not available\n";
            PanicButton();
        }
        state.divSym = fAlphaF * DivSymmetricGradient(data.fD2SolDx, DIM)
                     + (1. - fAlphaF) * DivSymmetricGradient(data.fD2SolDxPrev, DIM);
    }
}

int TransientNavierStokes::VariableIndex(const std::string &name) const{
    int var = NavierStokes::VariableIndex(name);
    if (var != -1) return var;
    if(!strcmp("Acceleration",name.c_str()))       return 11;
    return -1;
};

int TransientNavierStokes::NSolutionVariables(int var) const{
    int nsol = NavierStokes::NSolutionVariables(var);
    if (nsol != -1) return nsol;
    if (var == 11) return 3;
    return -1;
};

void TransientNavierStokes::Solution(IntPointData &data, int var, VecDouble &Sol){
    //Acceleration
    if (var == 11){
        Sol.setZero();
        for (int k = 0; k < fDimension; k++) Sol[k] = data.fDSolDt[k];
        return;
    };
    NavierStokes::Solution(data,var,Sol);
};

void TransientNavierStokes::UpdateTimeDerivatives(CompMesh *cmesh){
    for (Connect *c : cmesh->ConnectVec()){
        if (!c) continue;
        const int nshape = c->GetNShapeFunctions();
        for (int ishape = 0; ishape < nshape; ishape++){
            for (int j = fDimension; j--; ){
                const REAL u_ = c->GetSolution(j,ishape);
                const REAL uprev = c->GetPreviousSolution(j,ishape);
                const REAL accel = c->GetDSolutionDTime(j,ishape);
                const REAL accelUpdated = (u_- uprev)/(fGamma * fTimeStep) + accel * (fGamma - 1.) / fGamma;
                c->SetDSolutionDTime(j,accelUpdated,ishape);
            }
        }
    }
};
