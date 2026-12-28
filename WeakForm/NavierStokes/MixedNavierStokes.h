#ifndef MIXEDNAVIERSTOKES_H
#define MIXEDNAVIERSTOKES_H

#include "MixedStokes.h"

/// @brief Mixed velocity-pressure steady Navier-Stokes weak form, 2D and 3D, with optional SUPG and
/// LSIC stabilizations.
///
/// Find (u,p) such that, for all (v,q),
///     rho ((u.grad) u, v) + mu ((grad u + grad u^T), grad v) - (p, div v)
///         + tau_SUPG ((u.grad) v, r) + rho tau_LSIC (div v, div u) = (f, v)
///                                                     -(q, div u) = 0
/// with the strong momentum residual r = rho (u.grad) u + grad p - f. As in MixedStokes, data[0]
/// is the velocity space and data[1] the pressure space, and the pair must satisfy the inf-sup
/// condition (e.g. Taylor-Hood elements), so no pressure stabilization (PSPG) is needed. SUPG
/// controls the convective instabilities (high Reynolds numbers) and LSIC improves the mass
/// conservation; both are disabled by default (EnableSUPG, EnableLSIC).
///
/// Remarks on the stabilization:
///   - The strong residual includes the viscous term -mu div(grad u + grad u^T), computed with the
///     second derivatives of the shape functions (by finite differences in the element, see
///     ElementT::ComputeHighOrderSpatialDerivatives). Without it (UseViscousResidual(false)) SUPG
///     is not consistent for velocities of order >= 2 and the velocity L2 rate drops from 3 to 2.
///   - tau_SUPG = (1/tau1^2 + 1/tau2^2 + 1/tau3^2)^(-1/2), tau1 = h_U/(2|u|), tau3 = h_R^2/(12 nu),
///     tau2 a time scale (StabilizationTimeScale, not used by default) and tau_LSIC = tau_SUPG |u|^2,
///     with the element lengths h_U = 2 (sum_a |s.grad N_a|)^-1 (s = u/|u|) and
///     h_R = 2 dim (sum_k sum_a |dN_a/dx_k|)^-1, divided by the velocity order (VelocityOrder, default 2). The
///     lengths are computed with the shape functions N_a of the pressure space, which must be the
///     linear (vertex) functions, as in the lowest order Taylor-Hood elements.
///   - The tangent matrix neglects the derivatives of the stabilization parameters, so the
///     Newton-Raphson convergence is no longer quadratic when SUPG or LSIC are enabled.
/// The body force is given per unit volume. The local matrices are assembled by the kernels of
/// MixedStokes with the convective term.
class MixedNavierStokes : public MixedStokes{
protected:
    bool fSUPG = false;
    bool fLSIC = false;
    // polynomial order of the velocity space (the element lengths are divided by it)
    int fVelocityOrder = 2;
    // time scale tau2 of the stabilization parameter (<= 0: not used)
    REAL fStabilizationTimeScale = 0.;
    // include the viscous term in the strong residual of SUPG (second derivatives)
    bool fViscousResidual = true;

    /// @brief SUPG and LSIC stabilization parameters at the integration point
    Stabilization GetStabilization(const std::vector<IntPointData *> &data) const override;

public:
    /// @brief Mixed Navier-Stokes weak form constructor
    /// @param matid the physical tag
    /// @param dim problem dimension (2 or 3)
    /// @param density fluid density
    /// @param viscosity fluid dynamic viscosity
    MixedNavierStokes(int matid, int dim, REAL density, REAL viscosity);

    REAL &Density(){
        return fConvectionDensity;
    }

    /// @brief Enables (or disables) the SUPG stabilization
    void EnableSUPG(bool enable = true){
        fSUPG = enable;
    }

    /// @brief Enables (or disables) the LSIC (grad-div) stabilization
    void EnableLSIC(bool enable = true){
        fLSIC = enable;
    }

    /// @brief Includes (default) or not the viscous term in the strong residual of SUPG
    void UseViscousResidual(bool use = true){
        fViscousResidual = use;
    }

    /// @brief The second derivatives are needed by SUPG with the viscous residual
    bool NeedsSecondDerivatives(const IntPointData &) const override {
        return fSUPG && fViscousResidual;
    }

    /// @brief Polynomial order of the velocity space used in the stabilization parameters (default 2)
    int &VelocityOrder(){
        return fVelocityOrder;
    }

    /// @brief Time scale tau2 of the stabilization parameters (default 0: not used)
    REAL &StabilizationTimeScale(){
        return fStabilizationTimeScale;
    }
};

#endif
