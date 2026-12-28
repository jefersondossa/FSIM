#include "MixedElasticity.h"

MixedElasticity::MixedElasticity(int matid, int dim, REAL young, REAL poisson) : WeakForm() {
    this->fMatId = matid;
    fDimension = dim;
    this->fNState = dim;   // displacement components
    fYoungModulus = young;
    fPoissonRatio = poisson;
    this->fType = WeakFormType::kMixedElasticity;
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


namespace {
// Mixed u-p stiffness contribution for a strain-displacement matrix B with nstrain rows
// (Voigt notation, engineering shear strains):
//   [ B^T D B     B^T m phiP^T ] [u]
//   [ phiP m^T B  -phiP phiP^T/K ] [p]
// with m = (1,..,1,0,..,0) (dim ones), so that m^T B is the divergence of the shape functions.
template<int NSTRAIN, class TStrainMatrix, class TStrainRow>
void MixedStiffness(int dim, REAL WJ, REAL bulk, const MatrixDouble &D6, const TStrainMatrix &matB,
                    const VecDouble &phiP, MatrixDouble &Stiffness){
    const int ndofU = matB.cols();
    const int nphiP = phiP.size();
    const Eigen::Matrix<REAL,NSTRAIN,NSTRAIN> D = D6;

    // A = B^T D B WJ
    TStrainMatrix DBWJ = (D * matB) * WJ;
    Stiffness.topLeftCorner(ndofU, ndofU).noalias() += matB.transpose() * DBWJ;

    // C = B^T m phiP^T WJ in the upper-right block and its transpose in the lower-left block
    TStrainRow divB = matB.row(0) * WJ;
    for (int d = 1; d < dim; d++) divB += matB.row(d) * WJ;
    Stiffness.block(0, ndofU, ndofU, nphiP).noalias() += divB.transpose() * phiP.transpose();
    Stiffness.block(ndofU, 0, nphiP, ndofU).noalias() += phiP * divB;

    // V = -phiP phiP^T WJ / K
    Stiffness.block(ndofU, ndofU, nphiP, nphiP).noalias() -= (WJ / bulk) * (phiP * phiP.transpose());
}
}

void MixedElasticity::ComputeStiffness(int &index, std::vector<IntPointData *> &data, MatrixDouble &Stiffness){

    // weight function of the energy (1, or the Arlequin weight of the model)
    REAL WJ = data[0]->fWeight * data[0]->fJacA0 * data[0]->fWeightFunction[index];
    const int nphiU = data[0]->fPhi.size();
    const int ndofU = fDimension*nphiU;
    if (ndofU > kMaxStrainCols){
        std::cout << "MixedElasticity::ComputeStiffness: increase kMaxStrainCols (DenseEigen.h)\n";
        PanicButton();
    }
    const MatrixDouble &dphi = data[0]->fDPhiX0;
    const VecDouble &phiP = data[1]->fPhi;

    if (fDimension == 2){
        // B (3 x 2nphiU): (xx, yy, xy)
        StrainMatrix2D matB(3, ndofU);
        matB.setZero();
        for (int j = 0; j < nphiU; j++){
            matB(0,2*j  ) = dphi(0,j);
            matB(1,2*j+1) = dphi(1,j);
            matB(2,2*j  ) = dphi(1,j);
            matB(2,2*j+1) = dphi(0,j);
        }
        MixedStiffness<3,StrainMatrix2D,StrainRow2D>(2, WJ, fBulkModulus, fConstitutiveMatrix, matB, phiP, Stiffness);
    } else {
        // B (6 x 3nphiU): (xx, yy, zz, yz, xz, xy), the ordering of Elasticity3D
        StrainMatrix3D matB(6, ndofU);
        matB.setZero();
        for (int j = 0; j < nphiU; j++){
            matB(0,3*j  ) = dphi(0,j);
            matB(1,3*j+1) = dphi(1,j);
            matB(2,3*j+2) = dphi(2,j);
            matB(3,3*j+1) = dphi(2,j);
            matB(3,3*j+2) = dphi(1,j);
            matB(4,3*j  ) = dphi(2,j);
            matB(4,3*j+2) = dphi(0,j);
            matB(5,3*j  ) = dphi(1,j);
            matB(5,3*j+1) = dphi(0,j);
        }
        typedef Eigen::Matrix<REAL, 1, Eigen::Dynamic, Eigen::RowMajor, 1, kMaxStrainCols> StrainRow3D;
        MixedStiffness<6,StrainMatrix3D,StrainRow3D>(3, WJ, fBulkModulus, fConstitutiveMatrix, matB, phiP, Stiffness);
    }
}

void MixedElasticity::ComputeResidual(int &index, std::vector<IntPointData *> &data, VecDouble &Rhs){

    // int nphi = data[0]->fPhi.size() + data[1]->fPhi.size();
    int nphiU = data[0]->fPhi.size();


    // weight function of the energy (1, or the Arlequin weight of the model)
    REAL WJ = data[0]->fWeight * data[0]->fJacA0 * data[0]->fWeightFunction[index];
    // MatrixDouble matB(3,2*nphi);
    // matB.setZero();
   

    auto force = fForceFunction;
    VecDouble forcingF(fDimension);
    forcingF.setZero();
    VecDouble x_ = data[0]->fX;
    if (force) force(x_,forcingF);
    
    // for (int j = 0; j < nphi; j++){
    //     matB(0,fDimension*j  ) = data[0]->fDPhiX0(0,j);
    //     matB(1,fDimension*j+1) = data[0]->fDPhiX0(1,j);
    //     matB(2,fDimension*j  ) = data[0]->fDPhiX0(1,j);
    //     matB(2,fDimension*j+1) = data[0]->fDPhiX0(0,j);
    // }
    
    // VecDouble strain(3);
    // strain.setZero();
    // strain[0] = data[0]->fDSolDx(0,0);
    // strain[1] = data[0]->fDSolDx(1,1);
    // strain[2] = (data[0]->fDSolDx(0,1)+data[0]->fDSolDx(1,0));
    // VecDouble stress = fConstitutiveMatrix * strain;

    // Rhs -= matB.transpose() * stress * WJ;

    //Body force
    for (int i = nphiU; i--; ){
        const REAL phiWJ = data[0]->fPhi[i] * WJ;
        for (int d = 0; d < fDimension; d++) Rhs[fDimension*i + d] += forcingF[d] * phiWJ;
    };

    
};

void MixedElasticity::ComputeError(std::vector<IntPointData *> &data, VecDouble &errors){
    errors.resize(4);

    VecDouble uExact(fDimension);
    MatrixDouble DuExact(fDimension,fDimension);
    REAL pExact;
    VecDouble x_ = data[0]->fX;
    if (fExactSol){
        fExactSol(x_,uExact,DuExact);
    } else {
        std::cout << "Provide an exact solution." << std::endl;
        PanicButton();
    }
    const int dim = fDimension;
    REAL divEx = 0.;
    for (int d = 0; d < dim; d++) divEx += DuExact(d,d);
    // p = K \div \cdot u, K=bulkModulus
    pExact = fBulkModulus * divEx;
    REAL WJ = data[0]->fWeight * data[0]->fJacA0;

    //L2 displacement
    REAL L2 = 0.;
    for (int d = 0; d < dim; d++) L2 += (uExact[d]-data[0]->fSol[d])*(uExact[d]-data[0]->fSol[d]);
    errors[0] += L2 * WJ;

    //L2 Pressure
    errors[1] += ((pExact-data[1]->fSol[0])*(pExact-data[1]->fSol[0])) * WJ;

    // H1 (semi-norma) de u
    REAL semiH1 = 0.;
    REAL divh = 0.;
    for (int i = 0; i < dim; i++){
        divh += data[0]->fDSolDx(i,i);
        for (int j = 0; j < dim; j++) {
            REAL d = data[0]->fDSolDx(i,j) - DuExact(i,j);
            semiH1 += d*d;
        }
    }
    errors[2] += semiH1 * WJ;

    // div(u)
    REAL dDiv = divh - divEx;
    errors[3] += dDiv*dDiv * WJ;

    // VecDouble exactStrain(3);
    // exactStrain(0) = DuExact(0,0);
    // exactStrain(1) = DuExact(1,1);
    // exactStrain(2) = 0.5 * (DuExact(1,0) + DuExact(0,1));
    // auto exactStress = fConstitutiveMatrix * exactStrain;

    // VecDouble StrainMEF(3);
    // StrainMEF(0) = data.fDSolDx(0,0);
    // StrainMEF(1) = data.fDSolDx(1,1);
    // StrainMEF(2) = 0.5 * (data.fDSolDx(1,0) + data.fDSolDx(0,1));
    // auto StressMEF = fConstitutiveMatrix * StrainMEF;

    // REAL sigx = StressMEF[0] - exactStress[0];
    // REAL sigy = StressMEF[1] - exactStress[1];
    // REAL sigxy = StressMEF[2] - exactStress[2];

    // // Energy norm
    // errors[1] = (sigx*(StrainMEF[0]-exactStrain[0])+sigy*(StrainMEF[1]-exactStrain[1])+2.*sigxy*(StrainMEF[2]-exactStrain[2]));
	
	// // erro em norma L2 em tensoes
    // errors[2] = sigx*sigx + sigy*sigy + 2.*sigxy*sigxy;
    
	// // erro estimado na norma H1
    // REAL SemiH1 =0.;
    // for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++) SemiH1 += (data.fDSolDx(i,j) - DuExact(i,j)) * (data.fDSolDx(i,j) - DuExact(i,j));
	// errors[3] = errors[0] + SemiH1;
}

int MixedElasticity::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Displacement",name.c_str()))     return 1;
    if(!strcmp("SigmaX",name.c_str()))           return 2;
    if(!strcmp("SigmaY",name.c_str()))           return 3;
    if(!strcmp("TauXY",name.c_str()))            return 4;
    if(!strcmp("EpsilonX",name.c_str()))         return 5;
    if(!strcmp("EpsilonY",name.c_str()))         return 6;
    if(!strcmp("EpsilonXY",name.c_str()))        return 7;
    if(!strcmp("ExactDisplacement",name.c_str()))return 8;
    if(!strcmp("ExactSigmaX",name.c_str()))      return 9;
    if(!strcmp("ExactSigmaY",name.c_str()))      return 10;
    if(!strcmp("ExactTauXY",name.c_str()))       return 11;
    if(!strcmp("ExactEpsilonX",name.c_str()))    return 12;
    if(!strcmp("ExactEpsilonY",name.c_str()))    return 13;
    if(!strcmp("ExactEpsilonXY",name.c_str()))   return 14;
    if(!strcmp("ExactForce",name.c_str()))       return 15;
    if(!strcmp("Stress",name.c_str()))           return 16;
    if(!strcmp("Strain",name.c_str()))           return 17;
    if(!strcmp("SigmaZ",name.c_str()))           return 18;
    if(!strcmp("DeltaStrain",name.c_str()))      return 19;
    if(!strcmp("Pressure",name.c_str()))         return 20;
    if(!strcmp("J2",name.c_str()))               return 21;
    if(!strcmp("ExactPressure",name.c_str()))           return 22;

    // std::cout << "Post Process variable not implemented \n";
    // PanicButton();
    return -1;
};

int MixedElasticity::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
    case 8:
    case 15:
    case 16:
    case 17:
    case 19:
        return 3;
    case 2:
    case 3:
    case 4:
    case 5:
    case 6:
    case 7:
    case 9:
    case 10:
    case 11:
    case 12:
    case 13:
    case 14:
    case 18:
    case 20:
    case 21:
    case 22:
        return 1;

    default:
        // PanicButton();
        return -1;
    }
};

void MixedElasticity::Solution(std::vector<IntPointData *> &data, int var, VecDouble &Sol) {

    //Displacement
    if (var == 1){
        Sol[0] = data[0]->fSol[0];
        Sol[1] = data[0]->fSol[1];
        Sol[2] = fDimension == 3 ? data[0]->fSol[2] : 0.;
        return;
    };

    //Sigma X
    if (var == 2){
        // VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[0] = k * (epsilon[0] + fPoissonRatio * epsilon[1]);
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * ((1.-fPoissonRatio) * epsilon[0] + fPoissonRatio * epsilon[1]);
        // }        
        return;
    };

    //Sigma Y
    if (var == 3){
        // VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[0] = k * (fPoissonRatio * epsilon[0] + epsilon[1]);
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * (fPoissonRatio * epsilon[0] + (1.-fPoissonRatio) * epsilon[1]);
        // }      
        return;
    };

    //Tau XY
    if (var == 4){
        // VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[0] = k * (1.-fPoissonRatio) * epsilon[2];
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * (1.-2.*fPoissonRatio) * epsilon[2];
        // }      
        return;
    };

    //Epsilon X
    if (var == 5){
        // Sol[0] = data.fDSolDx(0,0);
        return;
    };
    //Epsilon Y
    if (var == 6){
        // Sol[0] = data.fDSolDx(1,1);
        return;
    };
    //Epsilon XY
    if (var == 7){
        // Sol[0] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        return;
    };


    VecDouble forcingF(fDimension);
    VecDouble x_ = data[0]->fX;
    if (fForceFunction) fForceFunction(x_,forcingF);

    VecDouble disp(fDimension);
    MatrixDouble gradDisp(fDimension,3);
    forcingF.setZero();
    disp.setZero();
    gradDisp.setZero();
    if (fExactSol) fExactSol(x_,disp,gradDisp);

    //Exact Displacement
    if (var == 8){
        Sol[0] = disp[0];
        Sol[1] = disp[1];
        Sol[2] = fDimension == 3 ? disp[2] : 0.;
        return;
    };
    
    //Exact Sigma X
    if (var == 9){
        VecDouble epsilon(3);
        epsilon[0] = gradDisp(0,0);
        epsilon[1] = gradDisp(1,1);
        epsilon[2] = gradDisp(0,1)+gradDisp(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[0] = k * (epsilon[0] + fPoissonRatio * epsilon[1]);
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * ((1.-fPoissonRatio) * epsilon[0] + fPoissonRatio * epsilon[1]);
        // }        
        return;
    };

    //Exact Sigma Y
    if (var == 10){
        VecDouble epsilon(3);
        epsilon[0] = gradDisp(0,0);
        epsilon[1] = gradDisp(1,1);
        epsilon[2] = gradDisp(0,1)+gradDisp(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[0] = k * (fPoissonRatio * epsilon[0] + epsilon[1]);
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * (fPoissonRatio * epsilon[0] + (1.-fPoissonRatio) * epsilon[1]);
        // }      
        return;
    };

    //Exact Tau XY
    if (var == 11){
        VecDouble epsilon(3);
        epsilon[0] = gradDisp(0,0);
        epsilon[1] = gradDisp(1,1);
        epsilon[2] = gradDisp(0,1)+gradDisp(1,0);
        // if (fPlaneStress){
        //     REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     Sol[2] = k * (1.-fPoissonRatio) * epsilon[2];
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[2] = k * (1.-2.*fPoissonRatio) * epsilon[2];
        // }      
        return;
    };

    //Exact Epsilon X
    if (var == 12){
        Sol[0] = gradDisp(0,0);
        return;
    };
    //Exact Epsilon Y
    if (var == 13){
        Sol[0] = gradDisp(1,1);
        return;
    };
    //Exact Epsilon XY
    if (var == 14){
        Sol[0] = gradDisp(0,1)+gradDisp(1,0);
        return;
    };

    //Exact Force
    if (var == 15){
        Sol[0] = forcingF[0];
        Sol[1] = forcingF[1];
        Sol[2] = fDimension == 3 ? forcingF[2] : 0.;
        return;
    };

    //Stress
    if (var == 16){
        VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     REAL fBulkModulus = fYoungModulus / (2. * (1.-fPoissonRatio));
        //     REAL fShearModulus = fYoungModulus / (2. * (1.+fPoissonRatio));
        //     REAL alpha = (3.*fBulkModulus - 2.*fShearModulus) / (3.*fBulkModulus + 4.*fShearModulus);
        //     MatrixDouble MatAux(3,3);
        //     MatAux.setZero();
        //     MatAux(0,0) = MatAux(1,1) = 1. + alpha;
        //     MatAux(0,1) = MatAux(1,0) = alpha;
        //     MatAux(2,2) = 0.5;
        //     MatAux *= 2.*fShearModulus;
        //     Sol = MatAux*epsilon;
        //     // REAL k = fYoungModulus / (1.-fPoissonRatio*fPoissonRatio);
        //     // Sol[0] = k * (epsilon[0] + fPoissonRatio * epsilon[1]);
        //     // Sol[1] = k * (fPoissonRatio * epsilon[0] + epsilon[1]);
        //     // Sol[2] = k * (1.-fPoissonRatio) * epsilon[2];
        // } else {
        //     REAL G = fYoungModulus / (2. * ( 1. + fPoissonRatio));
            
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * ((1.-fPoissonRatio) * epsilon[0] + fPoissonRatio * epsilon[1]);
        //     Sol[1] = k * (fPoissonRatio * epsilon[0] + (1.-fPoissonRatio) * epsilon[1]);
        //     Sol[2] = G * epsilon[2];
        // }
        return;
    };

    //Strain
    if (var == 17){
        // Sol[0] = data.fDSolDx(0,0);
        // Sol[1] = data.fDSolDx(1,1);
        // Sol[2] = (data.fDSolDx(0,1)+data.fDSolDx(1,0));
        return;
    };

    //Stress Z
    if (var == 18){
        // VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     Sol[0] = 0.;
        // } else {
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Sol[0] = k * (fPoissonRatio * epsilon[0] + fPoissonRatio * epsilon[1]);
        // }      
        return;
    };

    //Delta Strain
    if (var == 19){
        // Sol[0] = data.fDSolDx(0,0) - data.fDSolDxPrev(0,0);
        // Sol[1] = data.fDSolDx(1,1) - data.fDSolDxPrev(1,1);
        // Sol[2] = ((data.fDSolDx(0,1)+data.fDSolDx(1,0))-(data.fDSolDxPrev(0,1)+data.fDSolDxPrev(1,0)));
        // int index = data.fIndex;
        // Sol[0] = data.fDSolDx(0,0) - data.fElasticStrain[index].fXX();
        // Sol[1] = data.fDSolDx(1,1) - data.fElasticStrain[index].fYY();
        // Sol[2] = ((data.fDSolDx(0,1)+data.fDSolDx(1,0))+(data.fElasticStrain[index].fXY()*2.));
        // Sol[0] = data.fDSolDxPrev(0,0) + data.fDSolDx(0,0);
        // Sol[1] = data.fDSolDxPrev(1,1) + data.fDSolDx(1,1);
        // Sol[2] = (data.fDSolDxPrev(0,1)+data.fDSolDxPrev(1,0))+(data.fDSolDx(0,1)+data.fDSolDx(1,0));
        return;
    };

    //Pressure
    if (var == 20){
        Sol[0] = data[1]->fSol[0];
        return;
    };
    
    //J2
    if (var == 21){
        VecDouble epsilon(3);
        // epsilon[0] = data.fDSolDx(0,0);
        // epsilon[1] = data.fDSolDx(1,1);
        // epsilon[2] = data.fDSolDx(0,1)+data.fDSolDx(1,0);
        // if (fPlaneStress){
        //     PanicButton();
        // } else {
        //     REAL G = fYoungModulus / (2. * ( 1. + fPoissonRatio));
        //     REAL k = fYoungModulus / ((1.+fPoissonRatio)*(1.-2.*fPoissonRatio));
        //     Tensor3D Stress;
        //     Stress.fXX() = k * ((1.-fPoissonRatio) * epsilon[0] + fPoissonRatio * epsilon[1]);
        //     Stress.fYY() = k * (fPoissonRatio * epsilon[0] + (1.-fPoissonRatio) * epsilon[1]);
        //     Stress.fZZ() = k * (fPoissonRatio * epsilon[0] + fPoissonRatio * epsilon[1]);
        //     Stress.fXY() = G * epsilon[2];
        //     Sol[0] = Stress.J2();
        // }
        return;
    };

    //ExactP
    if (var == 22){
        REAL div = 0.;
        for (int d = 0; d < fDimension; d++) div += gradDisp(d,d);
        Sol[0] = fBulkModulus * div;
        return;
    }
};


MatrixDouble &MixedElasticity::ConstitutiveMatrix(){
    return fConstitutiveMatrix;
}