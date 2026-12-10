#ifndef Tresca_H
#define Tresca_H

#include "PlasticityModel.h"
#include "PlasticStep.h"

/// @brief Implements the linear hardening plasticity model
class Tresca : public PlasticityModel
{
private:
    enum ETrescaDirection{EMainPlane, ERightCorner, ELeftCorner};
    //The principal stresses
    //The principal deviatoric stresses (trial values after YieldFunction, updated values after PlasticMultiplier)
    REAL fS1 = 0., fS2 = 0., fS3 = 0.;
    //The trial principal deviatoric stresses (sorted: fS1Trial >= fS2Trial >= fS3Trial)
    REAL fS1Trial = 0., fS2Trial = 0., fS3Trial = 0.;
    std::vector<MatrixDouble> fEigenprojections;
    ETrescaDirection fReturnDirection = EMainPlane;

public:
    /// @brief Linear hardening plasticity model constructor
    /// @param elast elasticity model
    /// @param hardModulus hardening modulus
    /// @param yield yield stress
    Tresca(WeakForm *elast);

    /// @brief Overloads the updated weak form stiffness matrix computation for the plasticity model
    /// @param index integration point index
    /// @param data integration point data
    /// @param Stiffness vector of stiffness matrices
    void ComputeTangentStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness, Tensor3D &Stress) override;
    
    REAL YieldFunction(int &index, IntPointData &data, Tensor3D &Stress) override;

    Tensor3D FlowVector(Tensor3D &Stress);

    REAL PlasticMultiplier(int &index, IntPointData &data, Tensor3D &Stress) override;

    void UpdateStateVariables(int &index, IntPointData &data, Tensor3D &Stress) override;
    
};



#endif