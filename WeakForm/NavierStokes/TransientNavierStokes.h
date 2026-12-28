#ifndef TRANSIENTELEMENTNAVIERSTOKES_H
#define TRANSIENTELEMENTNAVIERSTOKES_H

#include "NavierStokes.h"
#include "TransientWeakForm.h"

/// @brief Implements the stabilized transient Navier-Stokes weak form: SUPG, PSPG and LSIC stabilizations are
/// employed, with the generalized-alpha time integration (Jansen, Whiting and Hulbert).
///
/// The momentum equation is evaluated at t_{n+alpha_f} for the velocity (u_{n+alpha_f}) and at
/// t_{n+alpha_m} for the acceleration; the pressure is taken at t_{n+1}. The local matrices are
/// assembled by the kernels of Stokes. Here the body force is given per unit mass (the momentum
/// equation uses rho f).
class TransientNavierStokes : public NavierStokes, public TransientWeakForm{
protected:
    REAL fSpectralRadius;
    REAL fAlphaM;
    REAL fAlphaF;
    REAL fGamma;

    /// @brief Fills the interpolated state at the generalized-alpha instants
    void ComputePointState(IntPointData &data, PointState &state) const override;

    /// @brief Stabilization parameters with the time scale dt/2
    StabilizationParameters GetStabilizationParameter(const IntPointData &data, const PointState &state) const override;

public:
    /// @brief Navier-Stokes flow weak form constructor
    /// @param matid physical tag
    /// @param dim problem dimension (2 or 3)
    /// @param density fluid density
    /// @param viscosity fluid dynamic viscosity
    /// @param dTime time step
    /// @param specRadius spectral radius of the amplification matrix at infinite time step
    TransientNavierStokes(int matid, int dim, REAL density, REAL viscosity, REAL dTime, REAL specRadius);

    /// @brief Returns the variable index of a given solution variable
    /// @param name solution variable name
    /// @return solution variable's index
    int VariableIndex(const std::string &name) const override;

    /// @brief Returns the number of solution variables of a given post processing variable
    /// @param var solution variable's index
    /// @return number of solution variables
    int NSolutionVariables(int var) const override;
    
    /// @brief Post process the results for a given solution variable
    /// @param data integration point data
    /// @param var solution variable's index
    /// @param Sol solution vector
    void Solution(IntPointData &data, int var, VecDouble &Sol) override;

    /// @brief Updates the acceleration at the end of the time step
    void UpdateTimeDerivatives(CompMesh *cmesh) override;
};


#endif
