#ifndef ELASTICITYPOSITIONAL2D_H
#define ELASTICITYPOSITIONAL2D_H

#include "WeakForm.h"
/// @brief Implements the elasticity 2D problem in the positional formulation;
/// The material is of Saint-Venant-Kirchhoff type
class ElasticityPositional2D : public WeakForm{
protected:
    // True if plane stress, false if plane strain
    bool fPlaneStress = true;
    // Material Young modulus
    REAL fYoungModulus;
    // Material Poisson's ratio
    REAL fPoissonRatio;
    // Constitutive matrix
    MatrixDouble fConstitutiveMatrix;

    REAL fThickness = 1.0;

    /// @brief Second Piola-Kirchhoff stress (Saint-Venant-Kirchhoff) for a given deformation gradient
    /// @param dy_dx deformation gradient A1 * A0^-1
    /// @return 2x2 second Piola-Kirchhoff stress tensor
    Matrix2R SPKStress(const SmallMatR &dy_dx) const;

    /// @brief Subtracts the internal force vector int(S : dE/dy) from Rhs (times the weight function)
    /// @param index integration point index
    /// @param data integration point data
    /// @param S second Piola-Kirchhoff stress (only the 2x2 in-plane block is used)
    /// @param Rhs residual vector
    template<class TStress>
    void SubtractInternalForce(int index, IntPointData &data, const TStress &S, VecDouble &Rhs) const;

    /// @brief Adds the body force (dead load per unit reference volume, the forcing function if
    /// it is given) to Rhs, times the weight function
    void AddBodyForce(int index, IntPointData &data, VecDouble &Rhs) const;

public:
    //Positional elasticity 2D constructor
    ElasticityPositional2D(int matid, REAL young, REAL poisson, REAL thick = 1., bool planes = true);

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
    void ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs, Tensor3D &Stress) override;
    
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

    bool &PlaneState(){
        return fPlaneStress;
    }
};


#endif