#ifndef INTPOINTDATA
#define INTPOINTDATA

#include "DataTypes.h"
#include "Tensor3D.h"
#include <optional>

class Element;

class IntPointData {

public:
    Element* fElement = nullptr;
    int fElementIndex;
    int fIndex;
    /// @brief Jacobian transform related to the initial mesh
    MatrixDouble fA0 = {};
    /// @brief Inverse Jacobian transform related to the initial mesh
    MatrixDouble fA0Inv = {};
    /// @brief Element local axes related to the initial mesh
    MatrixDouble fAxes0 = {};
   
    /// @brief Jacobian transform related to the current mesh
    MatrixDouble fA1 = {};
    MatrixDouble fA1Prev = {};
    /// @brief Element local axes related to the current mesh
    MatrixDouble fAxes1 = {};
    MatrixDouble fAxes1Prev = {};

    /// @brief Initial element Jacobian determinant
    REAL fJacA0 = {};
    /// @brief Current element Jacobian determinant
    REAL fJacA1 = {};

    /// @brief Integration weight
    REAL fWeight = {};
    /// @brief Integration point coordinates in local axes
    VecDouble fAdimCoord = {};

    /// @brief Integration point in the initial mesh
    VecDouble fX = {};
    /// @brief Integration point in the current mesh
    VecDouble fX1 = {};
    
    /// @brief Shape functions
    VecDouble    fPhi = {};
    /// @brief Shape functions derivatives related to the local axes
    MatrixDouble fDPhi = {};
    /// @brief Shape function derivatives related to the initial mesh
    MatrixDouble fDPhiX0 = {};
    /// @brief Shape functions second spatial derivatives (dim*dim x nphi): fD2PhiX0(b*dim+c, a) = d2phi_a/dx_b dx_c
    MatrixDouble fD2PhiX0 = {};
    /// @brief Shape function derivatives related to the current mesh
    MatrixDouble fDPhiX1 = {};

    /// @brief Arlequin Weight function
    VecDouble fWeightFunction = {};
    /// @brief Previous time step Arlequin weight function
    VecDouble fPrevWeightFunction = {};
    /// @brief Signaled distance
    VecDouble fDistFunction = {};

    /// @brief Solution
    VecDouble fSol = {};
    /// @brief Solution in each node
    VecDouble fSolNodes = {};
    /// @brief Solution gradient
    MatrixDouble fDSolDx = {};
    /// @brief Solution second derivatives (nstate x dim*dim): fD2SolDx(k, b*dim+c) = d2u_k/dx_b dx_c
    /// (only when fNeedsD2Phi)
    MatrixDouble fD2SolDx = {};
    /// @brief Solution gradient in the parametric space
    MatrixDouble fDSolDAdim = {};
    /// @brief Solution first time derivative
    VecDouble fDSolDt = {};
    /// @brief Solution second time derivative
    VecDouble fDSolDDt = {};
    /// @brief Previous time/load step Solution
    VecDouble fSolPrev = {};
    /// @brief Solution gradient
    MatrixDouble fDSolDxPrev = {};
    /// @brief Previous time/load step solution second derivatives (as fD2SolDx; only when
    /// fNeedsD2Phi and the previous solution is interpolated)
    MatrixDouble fD2SolDxPrev = {};

    /// @brief Flags implemented to compute or not the solution and its derivatives
    bool fNeedsSol = false;
    bool fNeedsDSol = false;
    bool fNeedsTimeDerivatives = false;
    bool fNeedsDSolDAdim = false;
    /// @brief Second spatial derivatives of the shape functions (fD2PhiX0) and of the solution (fD2SolDx)
    bool fNeedsD2Phi = false;

    VecDouble fYieldFunction = {};
    VecDouble fEffectivePlasticStrain = {};
    std::vector<Tensor3D> fElasticStrain = {};
    std::vector<Tensor3D> fElasticStress = {};
    std::vector<Tensor3D> fElasticStrainIncrement = {};
    VecDouble fPlasticMultiplier = {};

    /// @brief Element contribution to the global stiffness matrix
    std::optional<MatrixDouble> fStiffnessMatrix = {};

    /// @brief Element contribution to the global rhs
    VecDouble fRHS = {};
};


#endif