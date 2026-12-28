#ifndef MIXEDSTOKES_H
#define MIXEDSTOKES_H

#include "WeakForm.h"

/// @brief Stable (non stabilized) mixed velocity-pressure Stokes weak form, 2D and 3D.
///
/// Find (u,p) such that, for all (v,q),
///     mu ((grad u + grad u^T), grad v) - (p, div v) = (f, v)
///                                       -(q, div u) = 0
/// The velocity and the pressure live in different meshes (MixedCompMesh: data[0] is the
/// velocity, data[1] the pressure), so the pair must satisfy the inf-sup condition, e.g. the
/// Taylor-Hood elements (velocity of order k, continuous pressure of order k-1, k >= 2).
/// No stabilization is added: compare with the PSPG stabilized equal order weak form Stokes.
///
/// The exact solution, when provided, returns u = (velocity, pressure) (dim+1 entries) and
/// gradU = (grad velocity; grad pressure) ((dim+1) x dim, gradU(i,j) = du_i/dx_j).
class MixedStokes : public WeakForm{
protected:
    // Fluid dynamic viscosity
    REAL fViscosity;
    // Density of the convective term rho ((u.grad) u, v): zero for the Stokes problem (see MixedNavierStokes)
    REAL fConvectionDensity = 0.;

    /// @brief Integration weight times the jacobian (and the Arlequin weight function)
    REAL IntegrationWeight(int index, const IntPointData &data) const;

    /// @brief Body force at the integration point
    void ComputeForce(const IntPointData &data, SmallVecR &force) const;

    /// @brief SUPG and LSIC stabilization parameters (only used with the convective term)
    struct Stabilization {
        REAL tSUPG = 0.;
        REAL tLSIC = 0.;
    };

    /// @brief Stabilization parameters at the integration point (none for the Stokes problem)
    virtual Stabilization GetStabilization(const std::vector<IntPointData *> &data) const;

    /// @brief Strong momentum residual rho (u.grad) u + grad p - f - mu div(grad u + grad u^T) (the
    /// viscous term only when the second derivatives are available, see NeedsSecondDerivatives)
    SmallVecR StrongMomentumResidual(const std::vector<IntPointData *> &data, const SmallVecR &force) const;

public:
    /// @brief Mixed Stokes weak form constructor
    /// @param matid the physical tag
    /// @param dim problem dimension (2 or 3)
    /// @param viscosity fluid dynamic viscosity
    MixedStokes(int matid, int dim, REAL viscosity);

    /// @brief Stiffness matrix of the velocity-pressure pair
    /// @param index integration point index
    /// @param data integration point data of the velocity (data[0]) and pressure (data[1]) spaces
    /// @param Stiffness element matrix: velocity dofs first, then the pressure dofs
    void ComputeStiffness(int &index, std::vector<IntPointData *> &data, MatrixDouble &Stiffness) override;

    /// @brief Residual F - K U: body force minus the internal forces of the current solution
    /// (the right hand side of the linear problem when the solution is zero)
    void ComputeResidual(int &index, std::vector<IntPointData *> &data, VecDouble &Rhs) override;

    /// @brief Errors {L2 velocity, H1 seminorm velocity, L2 pressure, L2 div(velocity)} (squared)
    void ComputeError(std::vector<IntPointData *> &data, VecDouble &errors) override;

    int VariableIndex(const std::string &name) const override;

    int NSolutionVariables(int var) const override;

    /// @brief Velocity (1), Pressure (2), ExactVelocity (3), ExactPressure (4)
    void Solution(std::vector<IntPointData *> &data, int var, VecDouble &Sol) override;

    REAL &Viscosity(){
        return fViscosity;
    }
};

#endif
