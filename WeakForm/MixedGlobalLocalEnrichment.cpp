#include "MixedGlobalLocalEnrichment.h"

MixedGlobalLocalEnrichment::MixedGlobalLocalEnrichment(int matid, int dimension, REAL young, REAL poisson) : WeakForm() {
    this->fMatId = matid;
    this->fNState = 2;
    fDimension = dimension;
    fYoungModulus = young;
    fPoissonRatio = poisson;
    this->fType = WeakFormType::kMixedGlobalLocalEnrichment;
    fBulkModulus = fYoungModulus / (3. * (1. - 2. * fPoissonRatio));
    fShearModulus = fYoungModulus / (2. * (1. + fPoissonRatio));

    if (fDimension == 2) {
        fConstitutiveMatrix.resize(3,3);
        fConstitutiveMatrix.setZero();

        MatrixDouble I0 = MatrixDouble::Identity(3,3);
        I0(2,2) = 0.5;
        VecDouble m(3);
        m.setZero();
        m(0) = m(1) = 1.;

        fConstitutiveMatrix = 2. * fShearModulus * (I0 - 1./3. * m * m.transpose());

    } else if (fDimension == 3) {
        fConstitutiveMatrix.resize(6,6);
        fConstitutiveMatrix.setZero();

        MatrixDouble I0 = MatrixDouble::Identity(6,6);
        I0(3,3) = I0(4,4) = I0(5,5) = 0.5;
        VecDouble m(6);
        m.setZero();
        m(0) = m(1) = m(2) = 1.;

        fConstitutiveMatrix = 2. * fShearModulus * (I0 - 1./3. * m * m.transpose());
    } else {
        std::cerr << "Error: MixedElasticity only supports 2D and 3D problems." << std::endl;
        PanicButton();
    }
};

void MixedGlobalLocalEnrichment::ComputeStiffness(int &index, IntPointData &localdata, std::vector<IntPointData*> &globaldata, MatrixDouble &Stiffness){
    
    if (globaldata[0]->fA0.rows() != 2) return;

    REAL WJ = localdata.fWeight * localdata.fJacA0;
    const int nphiU = globaldata[0]->fPhi.size();
    const int nphiP = globaldata[1]->fPhi.size();
    const int ndofu = 2*nphiU*2;   // 2 standard + 2 enriched DOFs per shape function
    const int ndofp = nphiP;
    if (ndofu > kMaxStrainCols){
        std::cout << "MixedGlobalLocalEnrichment::ComputeStiffness: increase kMaxStrainCols (DenseEigen.h)\n";
        PanicButton();
    }

    REAL uXInterp = localdata.fSol[0];
    REAL uYInterp = localdata.fSol[1];
    REAL dUxdx = localdata.fDSolDx(0,0);
    REAL dUydy = localdata.fDSolDx(1,1);
    REAL dUxdy = localdata.fDSolDx(0,1);
    REAL dUydx = localdata.fDSolDx(1,0);

    // B = [B_standard, B_enriched] (3 x 4nphiU)
    StrainMatrix2D matBTot(3, ndofu);
    matBTot.setZero();
    const int off = 2*nphiU;
    for (int j = 0; j < nphiU; j++){
        const REAL dphix = globaldata[0]->fDPhiX0(0,j);
        const REAL dphiy = globaldata[0]->fDPhiX0(1,j);
        const REAL phi   = globaldata[0]->fPhi(j);

        matBTot(0,2*j  ) = dphix;
        matBTot(1,2*j+1) = dphiy;
        matBTot(2,2*j  ) = dphiy;
        matBTot(2,2*j+1) = dphix;

        matBTot(0,off+2*j  ) = dphix*uXInterp + phi*dUxdx;
        matBTot(1,off+2*j+1) = dphiy*uYInterp + phi*dUydy;
        matBTot(2,off+2*j  ) = dphiy*uXInterp + phi*dUxdy;
        matBTot(2,off+2*j+1) = dphix*uYInterp + phi*dUydx;
    }

    const Matrix3R D = fConstitutiveMatrix;
    const VecDouble &phiP = globaldata[1]->fPhi;

    // A = B^T D B WJ
    StrainMatrix2D DBWJ = (D * matBTot) * WJ;
    Stiffness.topLeftCorner(ndofu, ndofu).noalias() += matBTot.transpose() * DBWJ;

    // C = B^T m phiP^T WJ (m = (1,1,0)) and its transpose
    StrainRow2D divB = (matBTot.row(0) + matBTot.row(1)) * WJ;
    Stiffness.block(0, ndofu, ndofu, ndofp).noalias() += divB.transpose() * phiP.transpose();
    Stiffness.block(ndofu, 0, ndofp, ndofu).noalias() += phiP * divB;

    // V = -phiP phiP^T WJ / K
    Stiffness.block(ndofu, ndofu, ndofp, ndofp).noalias() -= (WJ / fBulkModulus) * (phiP * phiP.transpose());

    globaldata[0]->fJacA1 += WJ;
    // Stiffness += matBTot.transpose() * fConstitutiveMatrix * matBTot * WJ;

    // std::cout << "Stiffness =\n"<< Stiffness << std::endl;
};

void MixedGlobalLocalEnrichment::ComputeResidual(int &index, IntPointData &localdata, std::vector<IntPointData*> &globaldata, VecDouble &Rhs){
    
    // fForceFunction is the body force in the domain (2D) enriched elements, on the
    // standard and on the enriched DOFs, and the traction in the boundary (1D)
    // enriched elements (local Neumann boundary overlapping a global one), on the
    // enriched DOFs only: the standard part is integrated by the global Neumann
    // boundary elements.
    const bool isDomain = (globaldata[0]->fA0.rows() == 2);
    if (!fForceFunction) return;

    int nphi = globaldata[0]->fPhi.size();
    REAL WJ = localdata.fWeight * localdata.fJacA0;

    // MatrixDouble matB(3,2*nphi);
    // MatrixDouble matBEnr(3,2*nphi);
    // MatrixDouble matBTot(3, (matB.cols()+matBEnr.cols()));
    
    // matB.setZero();
    // matBEnr.setZero();
    // matBTot.setZero();

    auto force = fForceFunction;
    VecDouble forcingF(3);
    forcingF.setZero();
    VecDouble x_ = globaldata[0]->fX;
    if (force) force(x_,forcingF);

    REAL uXInterp = localdata.fSol[0];
    REAL uYInterp = localdata.fSol[1];
    // REAL dUxdx = localdata.fDSolDx(0,0);
    // REAL dUydy = localdata.fDSolDx(1,1);
    // REAL dUxdy = localdata.fDSolDx(0,1);
    // REAL dUydx = localdata.fDSolDx(1,0);
    
    // for (int j = 0; j < nphi; j++){
    //     matB(0,2*j  ) = globaldata.fDPhiX0(0,j);
    //     matB(1,2*j+1) = globaldata.fDPhiX0(1,j);
    //     matB(2,2*j  ) = globaldata.fDPhiX0(1,j);
    //     matB(2,2*j+1) = globaldata.fDPhiX0(0,j);

    //     matBEnr(0,2*j  ) = globaldata.fDPhiX0(0,j)*uXInterp + globaldata.fPhi(j)*dUxdx;
    //     matBEnr(1,2*j+1) = globaldata.fDPhiX0(1,j)*uYInterp + globaldata.fPhi(j)*dUydy;
    //     matBEnr(2,2*j  ) = globaldata.fDPhiX0(1,j)*uXInterp + globaldata.fPhi(j)*dUxdy;
    //     matBEnr(2,2*j+1) = globaldata.fDPhiX0(0,j)*uYInterp + globaldata.fPhi(j)*dUydx;
    // }

    // matBTot << matB, matBEnr;
    
    // VecDouble strain(3);
    // strain.setZero();
    // strain[0] = globaldata.fDSolDx(0,0);
    // strain[1] = globaldata.fDSolDx(1,1);
    // strain[2] = (globaldata.fDSolDx(0,1)+globaldata.fDSolDx(1,0));
    // VecDouble stress = fConstitutiveMatrix * strain;

    // Rhs -= matBTot.transpose() * stress * WJ;

    for (int i = nphi; i--; ){
        REAL shapeFi = globaldata[0]->fPhi[i];
        //External force
        if (isDomain){
            // Standard DOFs
            Rhs[2*i]   += forcingF[0] * shapeFi * WJ;
            Rhs[2*i+1] += forcingF[1] * shapeFi * WJ;
        }
        // Enriched DOFs (shape function phi_i * u_L)
        REAL Fx = forcingF[0] * uXInterp * shapeFi; 
        REAL Fy = forcingF[1] * uYInterp * shapeFi;
        Rhs[2*nphi + 2*i] += Fx * WJ;
        Rhs[2*nphi + 2*i+1] += Fy * WJ;
    };
};

int MixedGlobalLocalEnrichment::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Displacement",name.c_str()))     return 1;
    
    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int MixedGlobalLocalEnrichment::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
        return 3;

    default:
        PanicButton();
        return -1;
    }
};

void MixedGlobalLocalEnrichment::Solution(IntPointData &data, int var, VecDouble &Sol) {

    //Solution
    if (var == 1){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fSol[i];
        }
        return;
    };

}; 