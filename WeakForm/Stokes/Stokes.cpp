#include "Stokes.h"
#include "Element.h"
#include "ShapeTriangleLin.h"
#include "ShapeQuadrilateralLin.h"
#include "ShapeTetrahedronLin.h"
#include "ShapeHexahedron.h"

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
int Stokes::PolynomialOrder(const IntPointData &data, int dim){
    if (!data.fElement) return 1;
    const int nphi = data.fPhi.size();
    const ElementType type = data.fElement->Type();
    const bool simplex = type == ETriangle || type == ETetrahedron;
    for (int k = 1; k <= 20; k++){
        int n = 1;
        if (simplex){
            for (int i = 1; i <= dim; i++) n = n * (k + i) / i;   // binomial (k+dim, dim)
        } else {
            for (int i = 0; i < dim; i++) n *= k + 1;
        }
        if (n == nphi) return k;
        if (n > nphi) break;
    }
    return 1;
}

void Stokes::VertexFunctionGradients(const IntPointData &data, int dim, MatrixDouble &dphi){
    thread_local VecDouble xi, phi;
    thread_local MatrixDouble dphiRef;
    const ElementType type = data.fElement ? data.fElement->Type() : EPoint;
    int nc = 0;
    switch (type){
        case ETriangle:      nc = 3; break;
        case EQuadrilateral: nc = 4; break;
        case ETetrahedron:   nc = 4; break;
        case EHexahedron:    nc = 8; break;
        default: break;
    }
    if (nc == 0 || data.fAdimCoord.size() < dim){
        dphi = data.fDPhiX0.topRows(dim);
        return;
    }
    xi = data.fAdimCoord;
    phi.resize(nc);
    dphiRef.resize(dim, nc);
    VecInt orders;
    switch (type){
        case ETriangle:      ShapeTriangleLin::Shape(xi, phi, dphiRef, orders); break;
        case EQuadrilateral: ShapeQuadrilateralLin::Shape(xi, phi, dphiRef, orders); break;
        case ETetrahedron:   ShapeTetrahedronLin::Shape(xi, phi, dphiRef, orders); break;
        default:             ShapeHexahedron::Shape(xi, phi, dphiRef, orders); break;
    }
    // dN/dx_b = sum_a dN/dxi_a dxi_a/dx_b, dxi_a/dx_b = A0Inv(a,b)
    dphi.noalias() = data.fA0Inv.topLeftCorner(dim,dim).transpose() * dphiRef;
}

Stokes::StabilizationParameters Stokes::ComputeStabilization(const IntPointData &data, const PointState &state, REAL timeScale) const {
    const int DIM = fDimension;
    // linear functions of the vertices (element lengths) and polynomial order
    thread_local MatrixDouble dphi_dx;
    VertexFunctionGradients(data, DIM, dphi_dx);
    const REAL order = PolynomialOrder(data, DIM);
    const REAL tiny = 1.e-10;

    const REAL uNorm = state.adv.norm();
    REAL invTau2 = 0.;   // 1/tau^2 = 1/tau1^2 + 1/tau2^2 + 1/tau3^2

    // advective length h_UGN = 2 / sum_a |s.grad N_a|, s = c/|c|, and tau1 = h_UGN / (2|c|)
    if (uNorm > tiny){
        const SmallVecR s = state.adv / uNorm;
        const REAL sumS = (s.transpose() * dphi_dx).cwiseAbs().sum();
        if (sumS > tiny){
            const REAL tau1 = (2. / sumS / order) / (2. * uNorm);
            invTau2 += 1. / (tau1 * tau1);
        }
    }

    // viscous limit tau3 = h^2 / (12 nu) (the diffusive limit of the optimal parameter of the linear
    // elements, Brooks and Hughes), with the element length h = 2 dim / sum_k sum_a |dN_a/dx_k|, the
    // mean of the lengths 2 / sum_a |e_k.grad N_a| along the coordinate directions (h is the element
    // side for quadrilaterals, hexahedra and right triangles of any orientation; the length along a
    // diagonal direction gives the element diagonal or depends on the orientation of the simplex)
    const REAL sumAxes = dphi_dx.cwiseAbs().sum();
    const REAL hRGN = (sumAxes > tiny ? 2. * DIM / sumAxes : 2. / tiny) / order;
    const REAL tau3 = std::max(hRGN * hRGN / (12. * fViscosity / fDensity), tiny);
    invTau2 += 1. / (tau3 * tau3);

    if (timeScale > 0.) invTau2 += 1. / (timeScale * timeScale);

    StabilizationParameters tau;
    tau.tSUPG = 1. / std::sqrt(invTau2);
    tau.tPSPG = tau.tSUPG;
    tau.tLSIC = tau.tSUPG * uNorm * uNorm;
    return tau;
};

Stokes::StabilizationParameters Stokes::GetStabilizationParameter(const IntPointData &data, const PointState &state) const {
    return ComputeStabilization(data, state, fStabilizationTimeScale);
}

void Stokes::RequireSolution(IntPointData &data) const {
    if (!data.fNeedsDSol || !data.fNeedsSol){
        data.fNeedsDSol = true;
        data.fDSolDx.resize(fNState,fDimension);
        data.fNeedsSol = true;
        data.fSol.resize(fNState);
    }
}

SmallVecR Stokes::DivSymmetricGradient(const MatrixDouble &D2U, int dim){
    SmallVecR v(dim);
    for (int k = 0; k < dim; k++){
        REAL s = 0.;
        for (int l = 0; l < dim; l++) s += D2U(k, l*dim+l) + D2U(l, l*dim+k);
        v[k] = s;
    }
    return v;
}

void Stokes::ComputePointState(IntPointData &data, PointState &state) const {
    const int DIM = fDimension;
    state.adv.setZero(DIM);
    state.acc.setZero(DIM);
    state.gradU = data.fDSolDx.topLeftCorner(DIM,DIM);
    state.gradP = data.fDSolDx.row(DIM).head(DIM).transpose();
    state.p = data.fSol[DIM];
    state.force.setZero(DIM);
    if (fForceFunction){
        thread_local VecDouble forcingF;
        forcingF.setZero(std::max(DIM,3));
        fForceFunction(data.fX, forcingF);
        state.force = forcingF.head(DIM);
    }
    state.alphaF = 1.;
    state.massCoef = 0.;
    state.convection = false;
    state.secondDerivatives = data.fNeedsD2Phi;
    if (state.secondDerivatives) state.divSym = DivSymmetricGradient(data.fD2SolDx, DIM);
}

namespace {
// Equal order (Navier-)Stokes kernels, unrolled for the dimension. Unknowns are node interleaved:
// (u_1, ..., u_DIM, p) at each node, local dof ndof*i + k, ndof = DIM+1.
template<int DIM>
void EqualOrderStiffness(const VecDouble &phi, const MatrixDouble &dphi, REAL mu, REAL rho, REAL tS, REAL tP, REAL tL,
                         REAL aF, REAL massCoef, bool conv, const SmallVecR &adv, const SmallMatR &gradU,
                         const SmallVecR &r, const MatrixDouble *d2phi, REAL WJ, MatrixDouble &Stiffness){
    constexpr int ndof = DIM+1;
    const int nphi = phi.size();
    const Eigen::Index ld = Stiffness.outerStride();
    REAL *S = Stiffness.data();

    // per node quantities: SUPG weight w_i = c.grad phi_i, test function z_i = phi_i + tS w_i,
    // dG(i,l) = grad phi_i . du/dx_l (PSPG derivative)
    thread_local VecDouble w, z;
    thread_local MatrixDouble dG;
    w.setZero(nphi);
    dG.setZero(DIM,nphi);
    if (conv){
        for (int i = 0; i < nphi; i++){
            REAL wi = 0.;
            for (int m = 0; m < DIM; m++) wi += adv[m] * dphi(m,i);
            w[i] = wi;
            for (int l = 0; l < DIM; l++){
                REAL v = 0.;
                for (int m = 0; m < DIM; m++) v += dphi(m,i) * gradU(m,l);
                dG(l,i) = v;
            }
        }
    }
    z = phi + tS * w;

    // scaled coefficients
    const REAL cVisc = aF * mu * WJ;          // viscous
    const REAL cLSIC = aF * rho * tL * WJ;    // LSIC
    const REAL cConv = aF * rho * WJ;         // convection
    const REAL cSUPGw = aF * tS * WJ;         // derivative of the SUPG weight
    const REAL cMass = massCoef * rho * WJ;   // mass
    const REAL cPSPG = tP / rho * WJ;         // PSPG pressure
    // derivative of the viscous term of r, -mu aF (delta_kl lap phi_j + d2phi_j/dx_l dx_k), in the
    // SUPG (momentum) and PSPG (continuity) terms
    const REAL cVr = -mu * aF * WJ;
    REAL Dkl[DIM][DIM], rk[DIM];
    for (int k = 0; k < DIM; k++){
        rk[k] = cSUPGw * r[k];
        for (int l = 0; l < DIM; l++) Dkl[k][l] = cConv * gradU(k,l);
    }

    for (int j = 0; j < nphi; j++){
        const REAL phj = phi[j], wj = w[j];
        REAL dj[DIM];
        for (int m = 0; m < DIM; m++) dj[m] = dphi(m,j);
        REAL *colBase = S + (Eigen::Index)(ndof*j)*ld;
        REAL Hj[DIM][DIM], lapj = 0.;
        if (d2phi){
            for (int b = 0; b < DIM; b++) for (int c = 0; c < DIM; c++) Hj[b][c] = (*d2phi)(b*DIM+c, j);
            for (int b = 0; b < DIM; b++) lapj += Hj[b][b];
        }

        for (int i = 0; i < nphi; i++){
            const REAL phi_i = phi[i], zi = z[i], wi = w[i];
            REAL di[DIM];
            for (int m = 0; m < DIM; m++) di[m] = dphi(m,i);
            REAL g = 0.;
            for (int m = 0; m < DIM; m++) g += di[m] * dj[m];

            // diagonal (k == l) part: viscous Laplacian, convection c.grad du, mass
            REAL diag = cVisc * g + cMass * zi * phj;
            if (conv) diag += cConv * zi * wj;

            const int row = ndof*i;
            for (int l = 0; l < DIM; l++){
                REAL *col = colBase + l*ld + row;
                for (int k = 0; k < DIM; k++){
                    // grad u^T viscous term and LSIC
                    REAL v = cVisc * di[l] * dj[k] + cLSIC * di[k] * dj[l];
                    // du.grad c (Galerkin + SUPG) and derivative of the SUPG weight
                    if (conv) v += Dkl[k][l] * zi * phj + rk[k] * di[l] * phj;
                    if (conv && d2phi) v += cVr * tS * wi * ((k == l ? lapj : 0.) + Hj[l][k]);
                    if (k == l) v += diag;
                    col[k] += v;
                }
                // continuity (q, div u) and PSPG tau/rho (grad q, r)
                REAL q = aF * WJ * phi_i * dj[l] + massCoef * tP * WJ * di[l] * phj;
                if (conv) q += aF * tP * WJ * (di[l] * wj + dG(l,i) * phj);
                if (d2phi){
                    REAL h = di[l] * lapj;
                    for (int k = 0; k < DIM; k++) h += di[k] * Hj[k][l];
                    q += cVr * tP / rho * h;
                }
                col[DIM] += q;
            }
            // pressure gradient (Galerkin -(p, div v) + SUPG) and PSPG pressure
            REAL *colP = colBase + DIM*ld + row;
            for (int k = 0; k < DIM; k++) colP[k] += WJ * (tS * wi * dj[k] - di[k] * phj);
            colP[DIM] += cPSPG * g;
        }
    }
}

template<int DIM>
void EqualOrderResidual(const VecDouble &phi, const MatrixDouble &dphi, REAL mu, REAL rho, REAL tS, REAL tP, REAL tL,
                        bool conv, const SmallVecR &adv, const SmallMatR &gradU, const SmallVecR &gradP,
                        const SmallVecR &acc, const SmallVecR &force, REAL p, const SmallVecR *divSym,
                        REAL WJ, VecDouble &Rhs){
    constexpr int ndof = DIM+1;
    const int nphi = phi.size();

    REAL divU = 0.;
    for (int k = 0; k < DIM; k++) divU += gradU(k,k);
    // inertia - body force (m), strong momentum residual (r) and stress (sigma)
    REAL m[DIM], r[DIM], sigma[DIM][DIM];
    for (int k = 0; k < DIM; k++){
        REAL cu = 0.;
        for (int l = 0; l < DIM; l++) cu += gradU(k,l) * adv[l];
        m[k] = (rho * (acc[k] + cu) - force[k]) * WJ;
        r[k] = m[k] + gradP[k] * WJ;
        if (divSym) r[k] -= mu * (*divSym)[k] * WJ;
        for (int l = 0; l < DIM; l++) sigma[k][l] = mu * (gradU(k,l) + gradU(l,k)) * WJ;
        sigma[k][k] += (rho * tL * divU - p) * WJ;
    }
    const REAL cPSPG = tP / rho;

    REAL *R = Rhs.data();
    for (int i = 0; i < nphi; i++){
        const REAL phi_i = phi[i];
        REAL di[DIM];
        for (int l = 0; l < DIM; l++) di[l] = dphi(l,i);
        REAL wi = 0.;
        if (conv) for (int l = 0; l < DIM; l++) wi += adv[l] * di[l];
        const REAL zi = tS * wi;

        // momentum: (sigma, grad v) + (m, v) + tau_SUPG (c.grad v, r)
        REAL *Ri = R + ndof*i;
        REAL q = divU * phi_i * WJ;
        for (int k = 0; k < DIM; k++){
            REAL v = m[k] * phi_i + zi * r[k];
            for (int l = 0; l < DIM; l++) v += sigma[k][l] * di[l];
            Ri[k] -= v;
            q += cPSPG * di[k] * r[k];
        }
        // continuity + PSPG: (q, div u) + tau/rho (grad q, r)
        Ri[DIM] -= q;
    }
}
} // namespace

void Stokes::AddStiffness(const IntPointData &data, const PointState &st, const StabilizationParameters &tau,
                          REAL WJ, MatrixDouble &Stiffness) const {
    // strong momentum residual (derivative of the SUPG weight), with the viscous term when the
    // second derivatives are available
    SmallVecR r = fDensity * (st.acc + st.gradU * st.adv) + st.gradP - st.force;
    const MatrixDouble *d2phi = nullptr;
    if (st.secondDerivatives){
        r -= fViscosity * st.divSym;
        d2phi = &data.fD2PhiX0;
    }
    if (fDimension == 2){
        EqualOrderStiffness<2>(data.fPhi, data.fDPhiX0, fViscosity, fDensity, tau.tSUPG, tau.tPSPG, tau.tLSIC,
                               st.alphaF, st.massCoef, st.convection, st.adv, st.gradU, r, d2phi, WJ, Stiffness);
    } else {
        EqualOrderStiffness<3>(data.fPhi, data.fDPhiX0, fViscosity, fDensity, tau.tSUPG, tau.tPSPG, tau.tLSIC,
                               st.alphaF, st.massCoef, st.convection, st.adv, st.gradU, r, d2phi, WJ, Stiffness);
    }
}

void Stokes::AddResidual(const IntPointData &data, const PointState &st, const StabilizationParameters &tau,
                         REAL WJ, VecDouble &Rhs) const {
    const SmallVecR *divSym = st.secondDerivatives ? &st.divSym : nullptr;
    if (fDimension == 2){
        EqualOrderResidual<2>(data.fPhi, data.fDPhiX0, fViscosity, fDensity, tau.tSUPG, tau.tPSPG, tau.tLSIC,
                              st.convection, st.adv, st.gradU, st.gradP, st.acc, st.force, st.p, divSym, WJ, Rhs);
    } else {
        EqualOrderResidual<3>(data.fPhi, data.fDPhiX0, fViscosity, fDensity, tau.tSUPG, tau.tPSPG, tau.tLSIC,
                              st.convection, st.adv, st.gradU, st.gradP, st.acc, st.force, st.p, divSym, WJ, Rhs);
    }
}

void Stokes::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    RequireSolution(data);
    PointState state;
    ComputePointState(data, state);
    const StabilizationParameters tau = GetStabilizationParameter(data, state);
    const REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    AddStiffness(data, state, tau, WJ, Stiffness);
}

void Stokes::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){
    RequireSolution(data);
    PointState state;
    ComputePointState(data, state);
    const StabilizationParameters tau = GetStabilizationParameter(data, state);
    const REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    AddResidual(data, state, tau, WJ, Rhs);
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
    if(!strcmp("ExactVelocity",name.c_str()))      return 3;
    if(!strcmp("ExactPressure",name.c_str()))      return 4;
    
    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int Stokes::NSolutionVariables(int var) const{
    switch (var)
    {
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
};

void Stokes::Solution(IntPointData &data, int var, VecDouble &Sol){
    Sol.setZero();
    const int DIM = fDimension;

    //Velocity
    if (var == 1){
        for (int k = 0; k < DIM; k++) Sol[k] = data.fSol[k];
        return;
    };

    //Pressure
    if (var == 2){
        Sol[0] = data.fSol[DIM];
        return;
    };

    //Exact velocity and pressure (zero if the exact solution is not provided). The exact solution
    //returns u = (velocity, pressure) and gradU = (grad velocity; grad pressure)
    if (var == 3 || var == 4){
        if (!fExactSol) return;
        VecDouble uExact(DIM+1);
        MatrixDouble DuExact(DIM+1,DIM);
        uExact.setZero();
        DuExact.setZero();
        VecDouble x_ = data.fX;
        fExactSol(x_,uExact,DuExact);
        if (var == 3){
            for (int k = 0; k < DIM; k++) Sol[k] = uExact[k];
        } else {
            Sol[0] = uExact[DIM];
        }
        return;
    }
}
