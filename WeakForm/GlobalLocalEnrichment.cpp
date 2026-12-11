#include "GlobalLocalEnrichment.h"

GlobalLocalEnrichment::GlobalLocalEnrichment(int matid, int dimension, REAL young, REAL poisson, bool planes, REAL thick) : WeakForm() {
    this->fMatId = matid;
    fNState = 2;
    fYoungModulus = young;
    fPoissonRatio = poisson;
    fPlaneStress = planes;
    fThickness = thick;
    this->fType = WeakFormType::kGlobalLocalEnrichment;
    fConstitutiveMatrix.resize(3,3);
    fConstitutiveMatrix.setZero();


    if (fPlaneStress){//Plane Stress Matrix
        REAL fBulkModulus = fYoungModulus / (2. * (1.-fPoissonRatio));
        REAL fShearModulus = fYoungModulus / (2. * (1.+fPoissonRatio));
        REAL k = fYoungModulus / (1. - fPoissonRatio * fPoissonRatio);
        fConstitutiveMatrix(0,0) = k;
        fConstitutiveMatrix(0,1) = k * fPoissonRatio;
        fConstitutiveMatrix(1,0) = k * fPoissonRatio;
        fConstitutiveMatrix(1,1) = k;
        fConstitutiveMatrix(2,2) = k * (1. - fPoissonRatio) * 0.5; 
    }else{
        //Plane Strain Matrix
        REAL fBulkModulus = fYoungModulus / (3. * (1.-2.*fPoissonRatio));
        REAL fShearModulus = fYoungModulus / (2. * (1.+fPoissonRatio));
        REAL aux = fYoungModulus /(( 1. + fPoissonRatio)*(1.-2.*fPoissonRatio));
        fConstitutiveMatrix(0,0) = (1.-fPoissonRatio) * aux;
        fConstitutiveMatrix(0,1) = aux * fPoissonRatio;
        fConstitutiveMatrix(1,0) = aux * fPoissonRatio;
        fConstitutiveMatrix(1,1) = (1.-fPoissonRatio) * aux;
        fConstitutiveMatrix(2,2) = fShearModulus;
    } 
};

void GlobalLocalEnrichment::ComputeStiffness(int &index, IntPointData &localdata, IntPointData &globaldata, MatrixDouble &Stiffness){
    
    //Only contribute stiffness if we are in a 2D element
    if (globaldata.fA0.rows() != 2) return;

    if (!localdata.fNeedsSol){
        localdata.fNeedsSol = true;
        localdata.fSol.resize(fNState);
    }
    if (!globaldata.fNeedsSol){
        globaldata.fNeedsSol = true;
        globaldata.fSol.resize(fNState);
    }

    REAL WJ = localdata.fWeight * localdata.fJacA0;
    const int nphi = globaldata.fPhi.size();
    const int ndof = 4*nphi;   // 2 standard + 2 enriched DOFs per shape function
    if (ndof > kMaxStrainCols){
        std::cout << "GlobalLocalEnrichment::ComputeStiffness: increase kMaxStrainCols (DenseEigen.h)\n";
        PanicButton();
    }

    REAL uXInterp = localdata.fSol[0];
    REAL uYInterp = localdata.fSol[1];
    REAL dUxdx = localdata.fDSolDx(0,0);
    REAL dUydy = localdata.fDSolDx(1,1);
    REAL dUxdy = localdata.fDSolDx(0,1);
    REAL dUydx = localdata.fDSolDx(1,0);

    // B = [B_standard, B_enriched] (3 x 4nphi), on the stack. Columns 0..2nphi-1
    // are the standard DOFs, columns 2nphi..4nphi-1 the enriched ones
    StrainMatrix2D matBTot(3, ndof);
    matBTot.setZero();
    const int off = 2*nphi;
    for (int j = 0; j < nphi; j++){
        const REAL dphix = globaldata.fDPhiX0(0,j);
        const REAL dphiy = globaldata.fDPhiX0(1,j);
        const REAL phi   = globaldata.fPhi(j);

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
    StrainMatrix2D DBWJ = (D * matBTot) * WJ;
    Stiffness.topLeftCorner(ndof, ndof).noalias() += matBTot.transpose() * DBWJ;

    globaldata.fJacA1 += WJ;

    //std::cout << "Stiffness =\n"<< Stiffness << std::endl;
};

void GlobalLocalEnrichment::ComputeResidual(int &index, IntPointData &localdata, IntPointData &globaldata, VecDouble &Rhs){
   
    // fForceFunction is the body force in the domain (2D) enriched elements, on the
    // standard and on the enriched DOFs, and the traction in the boundary (1D)
    // enriched elements (local Neumann boundary overlapping a global one), on the
    // enriched DOFs only: the standard part is integrated by the global Neumann
    // boundary elements.
    const bool isDomain = (globaldata.fA0.rows() == 2);
    if (!fForceFunction) return;

    int nphi = globaldata.fPhi.size();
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
    VecDouble x_ = globaldata.fX;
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
        REAL shapeFi = globaldata.fPhi[i];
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

int GlobalLocalEnrichment::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Displacement",name.c_str()))     return 1;
    
    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int GlobalLocalEnrichment::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
        return 3;

    default:
        PanicButton();
        return -1;
    }
};

void GlobalLocalEnrichment::Solution(IntPointData &data, int var, VecDouble &Sol) {

    //Solution
    if (var == 1){
        for (int i = 0; i < fNState; i++){
            Sol[i] = data.fSol[i];
        }
        return;
    };

}; 