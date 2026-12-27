#ifndef MIXEDELASTICITY_H
#define MIXEDELASTICITY_H

#include "WeakForm.h"

/// @brief Mixed displacement-pressure (u-p) linear elasticity, 2D (plane strain) and 3D:
/// sigma = 2G dev(eps(u)) + p I, with div(u) - p/K = 0
class MixedElasticity : public WeakForm{
protected:
    // Young modulus
    REAL       fYoungModulus;
    // Poisson's ratio
    REAL       fPoissonRatio;
    REAL       fBulkModulus;
    REAL       fShearModulus;
    // Problem consitutive matrix
    MatrixDouble fConstitutiveMatrix;


public:  
    // MixedElasticity class constructor
    MixedElasticity(int matid, int dim, REAL young, REAL poisson);

    /// @brief Overloads the weak form stiffness matrix computation in the case more than one contribution is provided
    /// @param index integration point index
    /// @param data integration point data
    /// @param Stiffness vector of stiffness matrices
    void ComputeStiffness(int &index, std::vector<IntPointData *> &data, MatrixDouble &Stiffness) override;
    
    /// @brief Returns the weak form residual vector. It should never be called in this class
    /// @param index integration point index
    /// @param data integration point data
    /// @param Rhs residual vector
    void ComputeResidual(int &index, std::vector<IntPointData *> &data, VecDouble &Rhs) override;
    
    /// @brief Computes the element error. The exact solution shoul be provided.
    /// @param data integration point data
    /// @param errors vector storing all errors
    void ComputeError(std::vector<IntPointData *> &data, VecDouble &errors) override;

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
    void Solution(std::vector<IntPointData *> &data, int var, VecDouble &Sol) override;

    /// @brief Computes the material constitutive matrix (used in plasticity models)
    /// @return constitutive matrix
    MatrixDouble &ConstitutiveMatrix() override;

    /// @brief Returns the material young modulus
    /// @return Young modulus
    REAL &YoungModulus(){
        return fYoungModulus;
    }

    REAL &PoissonRatio(){
        return fPoissonRatio;
    }

};


#endif