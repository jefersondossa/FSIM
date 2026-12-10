#include "TrescaPerfectPlastic.h"
#include "ElasticTruss.h"
#include "Elasticity2D.h"
#include "PositionalTruss.h"
#include "ElasticityPositional2D.h"

TrescaPerfectPlastic::TrescaPerfectPlastic(WeakForm *elast) : PlasticityModel(elast){

   
}


void TrescaPerfectPlastic::ComputeTangentStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness, Tensor3D &Stress){
    
    // Fixed-size (stack) temporaries
    // fTangentTensor(i,j) = d(sigma_i)/d(epsilon^e,trial_j): principal stresses w.r.t. principal trial elastic strains
    Matrix3R fTangentTensor;
    fTangentTensor.setZero();
    // dSdEpsilon(i,k) = d(s_i)/d(e_k): principal deviatoric stresses w.r.t. principal deviatoric trial strains
    Matrix3R dSdEpsilon;
    dSdEpsilon.setZero();

    // Jacobian of the corner return (Box 8.3). Eqs. 8.52/8.53 are written in terms of this (negative) matrix.
    Matrix2R d;
    d(0,0) = d(1,1) = -4.*fShearModulus-fHardening;
    d(0,1) = d(1,0) = -2.*fShearModulus-fHardening;
    REAL detD = d(0,0)*d(1,1)-d(0,1)*d(1,0);

    switch (fReturnDirection)
    {
    case EMainPlane:
        {
            //Eq. 8.41
            REAL f = 2.*fShearModulus / (4.*fShearModulus + fHardening);
            dSdEpsilon(0,0) = dSdEpsilon(2,2) = 2.*fShearModulus * (1. - f);
            dSdEpsilon(1,1) = 2.*fShearModulus;
            dSdEpsilon(0,2) = dSdEpsilon(2,0) = 2.*fShearModulus * f;
        }
        break;
    case ERightCorner:
        {
            //Eq. 8.52
            dSdEpsilon(0,0) = 2.*fShearModulus * (1. - 8.*fShearModulus*fShearModulus/detD);
            dSdEpsilon(1,1) = 2.*fShearModulus * (1. + 2.*fShearModulus*d(0,0)/detD);
            dSdEpsilon(2,2) = 2.*fShearModulus * (1. + 2.*fShearModulus*d(1,1)/detD);
            dSdEpsilon(1,0) = dSdEpsilon(2,0) = 8.*fShearModulus*fShearModulus*fShearModulus/detD;
            dSdEpsilon(0,1) = 4.*fShearModulus*fShearModulus*(d(0,1)-d(0,0))/detD;
            dSdEpsilon(0,2) = 4.*fShearModulus*fShearModulus*(d(1,0)-d(1,1))/detD;
            dSdEpsilon(1,2) = -4.*fShearModulus*fShearModulus*(d(1,0))/detD;
            dSdEpsilon(2,1) = -4.*fShearModulus*fShearModulus*(d(0,1))/detD;
        }
        break;
    case ELeftCorner:
        {
            //Eq. 8.53
            dSdEpsilon(2,2) = 2.*fShearModulus * (1. - 8.*fShearModulus*fShearModulus/detD);
            dSdEpsilon(1,1) = 2.*fShearModulus * (1. + 2.*fShearModulus*d(0,0)/detD);
            dSdEpsilon(0,0) = 2.*fShearModulus * (1. + 2.*fShearModulus*d(1,1)/detD);
            dSdEpsilon(0,2) = dSdEpsilon(1,2) = 8.*fShearModulus*fShearModulus*fShearModulus/detD;
            dSdEpsilon(2,1) = 4.*fShearModulus*fShearModulus*(d(0,1)-d(0,0))/detD;
            dSdEpsilon(2,0) = 4.*fShearModulus*fShearModulus*(d(1,0)-d(1,1))/detD;
            dSdEpsilon(1,0) = -4.*fShearModulus*fShearModulus*(d(1,0))/detD;
            dSdEpsilon(0,1) = -4.*fShearModulus*fShearModulus*(d(0,1))/detD;
        }
        break;
    default:
        PanicButton();
        break;
    }

    // d(sigma_i)/d(eps_j) = sum_k d(s_i)/d(e_k) * (delta_kj - 1/3) + K
    for (int i = 0; i < 3; i++){
        for (int j = 0; j < 3; j++){
            REAL val = fBulkModulus;
            for (int k = 0; k < 3; k++){
                const REAL dkj = (k == j) ? 1. : 0.;
                val += dSdEpsilon(i,k)*(dkj - 1./3.);
            }
            fTangentTensor(i,j) = val;
        }
    }
    
    if (fElasticModel->Dimension() == 2){
        // Plane strain: zz is always a principal direction. Compose the in-plane Cartesian tangent
        // (Voigt XX, YY, XY with engineering shear strain) from the principal tangent (Box A.5 / Eq. A.44):
        // D = sum_{a,b} dsigma_a/deps_b E_a(x)E_b + (sigma_a-sigma_b)/(eps_a-eps_b) [I_S - E_a(x)E_a - E_b(x)E_b]
        const REAL sUpd[3] = {fS1, fS2, fS3};
        const REAL sTrial[3] = {fS1Trial, fS2Trial, fS3Trial};
        int iz = -1, nz = 0;
        for (int k = 0; k < 3; k++){
            if (fabs(fEigenprojections[k](2,2) - 1.) < 1.e-6){ iz = k; nz++; }
        }
        Matrix3R fTangent2D;
        fTangent2D.setZero();
        if (nz == 1){
            const int ia = (iz == 0) ? 1 : 0;
            const int ib = (iz == 2) ? 1 : 2;
            const REAL deps = (sTrial[ia]-sTrial[ib])/(2.*fShearModulus);
            if (fabs(sTrial[ia]-sTrial[ib]) > 1.e-8*std::max(1.,fabs(sTrial[ia])+fabs(sTrial[ib]))){
                Vector3R ea, eb, Is;
                ea << fEigenprojections[ia](0,0), fEigenprojections[ia](1,1), fEigenprojections[ia](0,1);
                eb << fEigenprojections[ib](0,0), fEigenprojections[ib](1,1), fEigenprojections[ib](0,1);
                Matrix3R IS;
                IS.setZero();
                IS(0,0) = IS(1,1) = 1.;
                IS(2,2) = 0.5;
                fTangent2D = fTangentTensor(ia,ia)*ea*ea.transpose() + fTangentTensor(ia,ib)*ea*eb.transpose()
                           + fTangentTensor(ib,ia)*eb*ea.transpose() + fTangentTensor(ib,ib)*eb*eb.transpose()
                           + (sUpd[ia]-sUpd[ib])/deps * (IS - ea*ea.transpose() - eb*eb.transpose());
            } else {
                // Repeated in-plane eigenvalues (Eq. A.45)
                Vector3R id2;
                id2 << 1., 1., 0.;
                Matrix3R IS;
                IS.setZero();
                IS(0,0) = IS(1,1) = 1.;
                IS(2,2) = 0.5;
                fTangent2D = (fTangentTensor(ia,ia)-fTangentTensor(ia,ib))*IS + fTangentTensor(ia,ib)*id2*id2.transpose();
            }
        } else {
            // Out-of-plane direction could not be identified (repeated eigenvalues): use the elastic operator
            Matrix6R elastic = 2.*fShearModulus*fIdentity4Dev + fBulkModulus*fId2xId2;
            const int order[3] = {XX, YY, XY};
            for (int i = 0; i < 3; i++){
                for (int j = 0; j < 3; j++){
                    fTangent2D(i,j) = elastic(order[i],order[j]);
                }
            }
        }
        // The elastic model's constitutive matrix is shared with the elastic integration points: restore it afterwards
        MatrixDouble elasticMatrix = fElasticModel->ConstitutiveMatrix();
        fElasticModel->ConstitutiveMatrix() = fTangent2D;
        fElasticModel->ComputeStiffness(index,data,Stiffness);
        fElasticModel->ConstitutiveMatrix() = elasticMatrix;
        return;
    } else if (fElasticModel->Dimension() == 3) {
        // The 3D Cartesian tangent (spectral composition, Box A.6) is not implemented
        std::cout << "Please check this implementation" << std::endl;
        PanicButton();
    } else {
        PanicButton();
    }
    
    fElasticModel->ComputeStiffness(index,data,Stiffness);
};

REAL TrescaPerfectPlastic::YieldFunction(int &index, IntPointData &data, Tensor3D &Stress){
    REAL YF = 0.;

    if (fPlaneStress){
         
    } else {
        VecDouble eigenvalues;
        auto deviatory = Stress.Deviatory();
        // Eigenvalues are returned sorted in descending order
        deviatory.SpectralDecomposition(eigenvalues,fEigenprojections);
        fS1 = fS1Trial = eigenvalues[0];
        fS2 = fS2Trial = eigenvalues[1];
        fS3 = fS3Trial = eigenvalues[2];
        REAL sigmay = 0.;
        fUniaxialYield(data.fEffectivePlasticStrain[index],sigmay,fHardening);
        YF = fS1-fS3-sigmay;
    }
    return YF;
}

REAL TrescaPerfectPlastic::PlasticMultiplier(int &index, IntPointData &data, Tensor3D &Stress){
    //Newton-Raphson to find plastic multiplier (Box 8.1 - 8.3)
    REAL dGamma = 0.;
    REAL s1 = 0.;
    REAL s2 = 0.;
    REAL s3 = 0.;
    const int maxIter = 50;
    const REAL tol = 1.e-8;
    fReturnDirection = EMainPlane;

    if (fPlaneStress){
        
    } else {
        // Trial principal deviatoric stresses (computed in YieldFunction)
        const REAL s1t = fS1Trial;
        const REAL s2t = fS2Trial;
        const REAL s3t = fS3Trial;
        const REAL epn = data.fEffectivePlasticStrain[index];

        // First attempt - return to main plane (Box 8.2)
        REAL sigmay = 0.;
        fUniaxialYield(epn,sigmay,fHardening);
        REAL PhiTil = s1t-s3t-sigmay;
        int niterations = 0;
        while (fabs(PhiTil) > tol*std::max(1.,fabs(sigmay))){
            if (++niterations > maxIter){
                std::cout << "TrescaPerfectPlastic::PlasticMultiplier: main plane return mapping did not converge\n";
                PanicButton();
            }
            REAL d = -4. * fShearModulus - fHardening;
            dGamma -= PhiTil/d;
            fUniaxialYield(epn+dGamma,sigmay,fHardening);
            PhiTil = s1t - s3t - 4.*fShearModulus*dGamma - sigmay;
        }
        s1 = s1t - 2. * fShearModulus * dGamma;
        s2 = s2t;
        s3 = s3t + 2. * fShearModulus * dGamma;

        //Check validity of main plane return
        if (s1 >= s2 && s2 >= s3){
            //Is in the main plane
            fReturnDirection = EMainPlane;
            data.fEffectivePlasticStrain[index] = epn + dGamma;
        } else {
            //Return to corner - Box 8.3 (always starting from the trial state)
            const bool rightCorner = (s1t + s3t - 2.*s2t > 0);
            Eigen::Matrix<REAL,2,1> PhiTilAB;
            const REAL sa = s1t-s3t;
            REAL sb;
            fUniaxialYield(epn,sigmay,fHardening);
            if (rightCorner){//Apply return to the RIGHT corner
                fReturnDirection = ERightCorner;
                sb = s1t-s2t;
            } else {//Apply return to the LEFT corner
                fReturnDirection = ELeftCorner;
                sb = s2t-s3t;
            }
            PhiTilAB[0] = sa-sigmay;
            PhiTilAB[1] = sb-sigmay;

            Eigen::Matrix<REAL,2,1> dGammaAB;
            dGammaAB.setZero();
            niterations = 0;
            while (fabs(PhiTilAB[0])+fabs(PhiTilAB[1]) > tol*std::max(1.,fabs(sigmay))){
                if (++niterations > maxIter){
                    std::cout << "TrescaPerfectPlastic::PlasticMultiplier: corner return mapping did not converge\n";
                    PanicButton();
                }
                Matrix2R d;
                d(0,0) = d(1,1) = -4.*fShearModulus - fHardening;
                d(0,1) = d(1,0) = -2.*fShearModulus - fHardening;
                dGammaAB -= d.inverse() * PhiTilAB;
                fUniaxialYield(epn + dGammaAB[0] + dGammaAB[1],sigmay,fHardening);
                PhiTilAB[0] = sa - 2.*fShearModulus*(2.*dGammaAB[0]+dGammaAB[1])-sigmay;
                PhiTilAB[1] = sb - 2.*fShearModulus*(dGammaAB[0]+2.*dGammaAB[1])-sigmay;
            }
            
            dGamma=dGammaAB[0]+dGammaAB[1];
            data.fEffectivePlasticStrain[index] = epn + dGamma;
             
            if (rightCorner){//Apply return to the RIGHT corner
                s1 = s1t - 2. * fShearModulus * (dGammaAB[0]+dGammaAB[1]);
                s2 = s2t + 2. * fShearModulus * dGammaAB[1];
                s3 = s3t + 2. * fShearModulus * dGammaAB[0];
            } else {//Apply return to the LEFT corner
                s1 = s1t - 2. * fShearModulus * dGammaAB[0];
                s2 = s2t - 2. * fShearModulus * dGammaAB[1];
                s3 = s3t + 2. * fShearModulus * (dGammaAB[0]+dGammaAB[1]);
            }  
        }
    }
    fS1 = s1;
    fS2 = s2;
    fS3 = s3;

#ifdef DEBUG_BUILD
    if (std::isnan(fS1)||std::isnan(fS2)||std::isnan(fS3)){
        PanicButton();
    }
#endif

    return dGamma;
}

void TrescaPerfectPlastic::UpdateStateVariables(int &index, IntPointData &data, Tensor3D &Stress){
    //Box 8.1
    REAL pressure = Stress.Trace() / 3.;

    MatrixDouble sn1 = (pressure + fS1) * fEigenprojections[0]
                     +(pressure + fS2) * fEigenprojections[1]
                     +(pressure + fS3) * fEigenprojections[2];
    Tensor3D StressN1(sn1);
    Stress = StressN1;


#ifdef DEBUG_BUILD
    if (std::isnan(Stress.fData.norm())){
        PanicButton();
    }
#endif

    Tensor3D epsilonUpdated(StressN1.Deviatory());
    epsilonUpdated /= (2. * fShearModulus);
    epsilonUpdated.fXY() *= 2.;
    epsilonUpdated.fXZ() *= 2.;
    epsilonUpdated.fYZ() *= 2.;
    Tensor3D Ident;
    REAL epslion_e_trial = data.fElasticStrain[index].Trace() / 3.;
    Ident.Identity();
    Ident *= epslion_e_trial;
    epsilonUpdated += Ident;
    //Update elastic strain
    data.fElasticStrain[index] = epsilonUpdated;

}   