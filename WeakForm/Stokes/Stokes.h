#ifndef ELEMENTSTOKES_H
#define ELEMENTSTOKES_H

#include "WeakForm.h"

/// @brief Implements the (PSPG) stabilized Stokes equation weak form (equal order velocity and
/// pressure spaces, state variables (u_1, ..., u_dim, p) at each node).
///
/// The local matrices of the equal order family (Stokes, NavierStokes, TransientNavierStokes)
/// are assembled by the common kernels AddStiffness and AddResidual, which implement the
/// SUPG/PSPG/LSIC stabilized (Navier-)Stokes equations
///   momentum:   rho a + rho (c.grad) u - div sigma(u,p) = f,   sigma = mu (grad u + grad u^T) - p I
///   continuity: div u = 0
/// with the strong momentum residual r = rho (a + (grad u) c) + grad p - f (the viscous term of
/// the strong residual is neglected) and the stabilization terms
///   SUPG: tau_SUPG ((c.grad) v, r),  PSPG: tau_PSPG/rho (grad q, r),  LSIC: rho tau_LSIC (div v, div u).
/// The Stokes problem is the particular case without the advective velocity c and acceleration a.
/// The body force f is given per unit volume.
class Stokes : public WeakForm{
protected:
    // Fluid dynamic viscosity
    REAL fViscosity;
    // Fluid density
    REAL fDensity;
    // Time scale of the stabilization parameter (tau_SUGN2): <= 0 removes it
    REAL fStabilizationTimeScale = 0.1;

    /// @brief Stabilization parameters at an integration point
    struct StabilizationParameters {
        REAL tSUPG = 0.;
        REAL tPSPG = 0.;
        REAL tLSIC = 0.;
    };

    /// @brief Interpolated state at an integration point, as used by the equal order kernels
    struct PointState {
        SmallVecR adv;        // advective velocity c (zero for the Stokes problem)
        SmallMatR gradU;      // velocity gradient (dim x dim), gradU(k,l) = du_k/dx_l
        SmallVecR gradP;      // pressure gradient
        SmallVecR acc;        // acceleration a (zero in the steady problems)
        SmallVecR force;      // body force per unit volume
        REAL p = 0.;          // pressure
        REAL alphaF = 1.;     // derivative of the velocity at the evaluation instant w.r.t. the unknown velocity
        REAL massCoef = 0.;   // derivative of the acceleration w.r.t. the unknown velocity
        bool convection = false; // the advective velocity is the velocity itself (Navier-Stokes)
        SmallVecR divSym;     // div(grad u + grad u^T), when the second derivatives are available
        bool secondDerivatives = false; // divSym is filled (the viscous term enters the strong residual)
    };

    /// @brief div(grad u + grad u^T)_k = sum_l d2u_k/dx_l dx_l + d2u_l/dx_l dx_k, from the second
    /// derivatives D2U(k, b*dim+c) = d2u_k/dx_b dx_c (IntPointData::fD2SolDx)
    static SmallVecR DivSymmetricGradient(const MatrixDouble &D2U, int dim);

    // viscous term -mu div(grad u + grad u^T) in the strong residual of SUPG/PSPG:
    // -1 automatic (elements of order >= 2), 0 never, 1 always
    int fViscousResidual = -1;

    /// @brief Polynomial order k of the element of the integration point data, from its type and
    /// number of shape functions (simplex: (k+dim)!/(k! dim!), tensor product: (k+1)^dim); 1 when
    /// the element is unknown
    static int PolynomialOrder(const IntPointData &data, int dim);

    /// @brief Spatial gradients (dim x ncorners) of the linear functions of the vertices of the
    /// element at the integration point (from the reference element and the jacobian, so that they
    /// do not depend on the basis); the shape functions of the data when the element is unknown
    static void VertexFunctionGradients(const IntPointData &data, int dim, MatrixDouble &dphi);

    /// @brief Computes the PSPG, SUPG and LSIC stabilization parameters:
    /// tau = (1/tau1^2 + 1/tau2^2 + 1/tau3^2)^(-1/2), with
    ///   tau1 = h_UGN/(2|c|), h_UGN = 2 (sum_a |s.grad N_a|)^-1 / k, s = c/|c| (Tezduyar),
    ///   tau2 = time scale,
    ///   tau3 = h^2/(12 nu), h = 2 dim (sum_k sum_a |dN_a/dx_k|)^-1 / k (diffusive limit of Brooks and Hughes);
    /// N_a are the linear functions of the vertices and k the polynomial order of the element (the
    /// length of the elements of order k is h/k); tau_PSPG = tau_SUPG and tau_LSIC = tau_SUPG |c|^2
    StabilizationParameters ComputeStabilization(const IntPointData &data, const PointState &state, REAL timeScale) const;

    /// @brief Stabilization parameters of the weak form (the Stokes problem has no advective velocity)
    virtual StabilizationParameters GetStabilizationParameter(const IntPointData &data, const PointState &state) const;

    /// @brief Fills the interpolated state of the Stokes problem (no advective velocity)
    virtual void ComputePointState(IntPointData &data, PointState &state) const;

    /// @brief Adds the tangent matrix of the equal order (Navier-)Stokes equations
    void AddStiffness(const IntPointData &data, const PointState &state, const StabilizationParameters &tau,
                      REAL WJ, MatrixDouble &Stiffness) const;

    /// @brief Adds the residual (minus the internal forces plus the external ones) of the equal order (Navier-)Stokes equations
    void AddResidual(const IntPointData &data, const PointState &state, const StabilizationParameters &tau,
                     REAL WJ, VecDouble &Rhs) const;

    /// @brief Makes sure the solution and its derivatives are interpolated at the integration points
    void RequireSolution(IntPointData &data) const;

public:
    /// @brief Stokes weak form constructor
    /// @param matid the physical tag
    /// @param dim problem dimension (2 or 3)
    /// @param density fluid density
    /// @param viscosity fluid dynamic viscosity
    Stokes(int matid, int dim, REAL density, REAL viscosity);

    /// @brief Overloads the weak form stiffness matrix computation in the case more than one contribution is provided
    /// @param index integration point index
    /// @param data integration point data
    /// @param Stiffness vector of stiffness matrices
    void ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness) override;

    /// @brief Returns the weak form residual vector. It should never be called in this class
    /// @param index integration point index
    /// @param data integration point data
    /// @param Rhs residual vector
    void ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs) override;

    /// @brief Computes the element error. The exact solution shoul be provided.
    /// @param data integration point data
    /// @param errors vector storing all errors
    void ComputeError(IntPointData &data, VecDouble &errors) override;

    /// @brief Returns the variable index of a given solution variable
    /// @param name solution variable name
    /// @return solution variable's index
    int VariableIndex(const std::string &name) const override;

    /// @brief Returns the number of solution variables of a given post processing variable
    /// @param var solution variable's index
    /// @return number of solution variables
    int NSolutionVariables(int var) const override;

    /// @brief Post process the results for a given solution variable. It should never be called here, but in the derived weak form.
    /// @param data integration point data
    /// @param var solution variable's index
    /// @param Sol solution vector
    void Solution(IntPointData &data, int var, VecDouble &Sol) override;

    /// @brief Includes or not the viscous term -mu div(grad u + grad u^T) in the strong residual of
    /// SUPG/PSPG. It uses the second derivatives of the shape functions (computed by finite
    /// differences in the element), and makes the stabilization consistent for elements of order
    /// >= 2. By default it is included in the elements of order >= 2 only: it vanishes for the
    /// linear simplices and, for the bilinear (trilinear) elements, the incomplete second
    /// derivatives degrade the pressure
    void UseViscousResidual(bool use = true){
        fViscousResidual = use ? 1 : 0;
    }

    /// @brief The second derivatives are needed by the viscous term of the strong residual
    bool NeedsSecondDerivatives(const IntPointData &data) const override {
        if (fViscousResidual >= 0) return fViscousResidual == 1;
        return PolynomialOrder(data, fDimension) >= 2;
    }

    /// @brief Time scale tau2 of the stabilization parameter of the steady problems (default 0.1; <= 0 removes it)
    REAL &StabilizationTimeScale(){
        return fStabilizationTimeScale;
    }
};


#endif
