#ifndef ELEMENTNAVIERSTOKES_H
#define ELEMENTNAVIERSTOKES_H

#include "Stokes.h"

/// @brief Implements the stabilized steady Navier-Stokes weak form: SUPG, PSPG and LSIC stabilizations are employed
/// (equal order velocity and pressure spaces, state variables (u_1, ..., u_dim, p) at each node).
///
///   rho (u.grad) u - div sigma(u,p) = f,   div u = 0,   sigma = mu (grad u + grad u^T) - p I
///
/// The local matrices are assembled by the kernels of Stokes with the advective velocity c = u.
/// The tangent matrix is the exact derivative of the residual for frozen stabilization parameters,
/// so the problem is solved by the Newton-Raphson method (NonLinearAnalysis). The body force is
/// given per unit volume.
class NavierStokes : public Stokes{
protected:
    /// @brief Fills the interpolated state (advective velocity = velocity)
    void ComputePointState(IntPointData &data, PointState &state) const override;

public:
    /// @brief Navier-Stokes flow weak form constructor
    /// @param matid physical tag
    /// @param dim problem dimension (2 or 3)
    /// @param density fluid density
    /// @param viscosity fluid dynamic viscosity
    NavierStokes(int matid, int dim, REAL density, REAL viscosity);

    /// @brief Returns the variable index of a given solution variable (-1 if it is not a variable of the weak form)
    /// @param name solution variable name
    /// @return solution variable's index
    int VariableIndex(const std::string &name) const override;

    /// @brief Returns the number of solution variables of a given post processing variable (-1 if unknown)
    /// @param var solution variable's index
    /// @return number of solution variables
    int NSolutionVariables(int var) const override;
};


#endif
