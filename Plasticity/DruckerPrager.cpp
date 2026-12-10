#include "DruckerPrager.h"

DruckerPrager::DruckerPrager(WeakForm *elast, REAL phi, REAL psi, bool oe) : PlasticityModel(elast){

    fInternalFriction = phi;
    fOuterEdges = oe;
    fDilatancyAngle = psi;

    if (fOuterEdges){
        //Equation 6.122 and 6.123
        fEta = 6.*sin(fInternalFriction)/(sqrt(3.)*(3.-sin(fInternalFriction)));
        fXi = 6.*cos(fInternalFriction)/(sqrt(3.)*(3.-sin(fInternalFriction)));
        fEtaBar = 6.*sin(fDilatancyAngle)/(sqrt(3.)*(3.-sin(fDilatancyAngle)));
        //fEtaBar = fEta com traço - Equation 6.163
    }
    else{
        fEta = 6.*sin(fInternalFriction)/(sqrt(3.)*(3.+sin(fInternalFriction)));
        fXi = 6.*cos(fInternalFriction)/(sqrt(3.)*(3.+sin(fInternalFriction))); 
        fEtaBar = 6.*sin(fDilatancyAngle)/(sqrt(3.)*(3.+sin(fDilatancyAngle)));
    }
    REAL tanphi = tan(fInternalFriction);
    REAL tanpsi = tan(fDilatancyAngle);
    fEta = 3. * tanphi / sqrt(9. + 12.*tanphi*tanphi);
    fXi = 3. / sqrt(9. + 12.*tanphi*tanphi);
    fEtaBar = 3. * tanpsi / sqrt(9. + 12.*tanpsi*tanpsi);


    fAlpha = fXi/fEtaBar;
    fBeta = fXi/fEta;
    //Equation 8.120

}

void DruckerPrager::ComputeTangentStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness, Tensor3D &Stress){
    
    // 6x6 Voigt tangent tensor on the stack
    Matrix6R fTangentTensor;
    fTangentTensor.setZero();
    //std::cout << "Put the tangent elastoplastic tensor here.\n";

    if (fPlaneStress){
        PanicButton();
    } else {
        //Elastic Tensor
        fTangentTensor = 2.*fShearModulus*fIdentity4Dev + fBulkModulus*fId2xId2;
        // if (fApex){
        //     fTangentTensor3D = fBulkModulus*(1.-fBulkModulus/(fBulkModulus+fAlpha*fBeta*fHardening))*fId2xId2;  
        // }else{
        //     REAL A = 1./(fShearModulus + fBulkModulus*fEta*fEtaBar + fXi*fXi*fHardening);
        //     REAL sq2 = sqrt(2.);
        //     REAL devstrainnorm = fTrialDevStrain.Norm();
        //     if (fabs(devstrainnorm) > 1.e-10){
        //         fTrialDevStrain /= devstrainnorm;
        //     } else {
        //         fTrialDevStrain.Zero();
        //     }
        //     // fTrialDevStrain.Zero();
        //     Tensor3D Ident;
        //     Ident.Identity();
        //     auto DxD = fTrialDevStrain.TensorProduct(fTrialDevStrain);
        //     auto DxI = fTrialDevStrain.TensorProduct(Ident);
        //     auto IxD = Ident.TensorProduct(fTrialDevStrain);
            
        //     fTangentTensor3D = 2. * fShearModulus * (1. - data.fPlasticMultiplier[index]/(sq2 * devstrainnorm)) * fIdentity4Dev
        //                    + 2. * fShearModulus * (data.fPlasticMultiplier[index]/(sq2 * devstrainnorm) - fShearModulus*A) * DxD
        //                    - sq2*fShearModulus*A*fBulkModulus*(fEta*DxI + fEtaBar*IxD)
        //                    + fBulkModulus * (1. - fBulkModulus * fEta * fEtaBar * A)*fId2xId2;
        // }
    }

    if (fElasticModel->Dimension() == 2){
        const int order[3] = {XX, YY, XY};
        Matrix3R fTangent2D;
        for (int i = 0; i < 3; i++){
            for (int j = 0; j < 3; j++){
                fTangent2D(i,j) = fTangentTensor(order[i],order[j]);
            }
        }
        fElasticModel->ConstitutiveMatrix() = fTangent2D;
    } else if (fElasticModel->Dimension() == 3) {
        fElasticModel->ConstitutiveMatrix() = fTangentTensor;
    } else {
        PanicButton();
    }
    
    fElasticModel->ComputeStiffness(index,data,Stiffness);
};
    
void DruckerPrager::ComputeError(IntPointData &data, VecDouble &errors){
    fElasticModel->ComputeError(data,errors);
};


REAL DruckerPrager::YieldFunction(int &index, IntPointData &data, Tensor3D &Stress){
    REAL YF = 0.;
    REAL fCohesion = 0.;
    if (fPlaneStress){
         
    } else {
        //Equation 8.101
        REAL p = Stress.Trace()/3.;
        
        fUniaxialYield(data.fEffectivePlasticStrain[index],fCohesion,fHardening);
        // J2 may be slightly negative due to round-off for (nearly) hydrostatic states
        YF = sqrt(std::max(0.,Stress.J2())) + fEta*p - fXi*fCohesion;
    }
    // REAL tanphi = tan(fInternalFriction);
    // fAlpha2 = tanphi / sqrt(9. + 12.*tanphi*tanphi);
    // fK = 3.*fCohesion / sqrt(9. + 12.*tanphi*tanphi); 
    // REAL YF2 = sqrt(Stress.J2()) - fAlpha2 * Stress.I1() - fK;
    return YF;
}

REAL DruckerPrager::PlasticMultiplier(int &index, IntPointData &data, Tensor3D &Stress){
    //Newton-Raphson to find plastic multiplier

    // fEtaBar criasdo no .h
    // REAL plinha = sqrt(Stress.J2()) / fK * (1. + 9.*fAlpha2*fAlpha2*fBulkModulus/fShearModulus);
    // REAL sigmaDepsilon = data.fElasticStrainIncrement[index].DoubleContraction(Stress);
    // REAL demm = data.fElasticStrainIncrement[index].Trace();
    // REAL lambda = (sigmaDepsilon-(fK/(3.*fAlpha2))*demm*(plinha-1.))/(plinha*fK);
    //  auto plaststrain = data.fEffectivePlasticStrain[index];
    // REAL dGamma = 0.;
    // if (fPlaneStress){
    //     PanicButton();
    // } else {
    //     REAL p = Stress.Trace()/3.;
    //     REAL sqJ2 = sqrt(Stress.J2());

    //     REAL fCohesion = 0.;
    //     fUniaxialYield(data.fEffectivePlasticStrain[index],fCohesion,fHardening);
    //     REAL PhiTil = sqJ2 + fEta*p -fXi*fCohesion;

    //     int maxiter = 100;
    //     int iter = 0;
    //     while (fabs(PhiTil) > 1.e-5){
    //         iter++;
    //         if (iter == maxiter) break;
    //         REAL d = -fShearModulus - fBulkModulus*fEtaBar*fEta - fHardening*fXi*fXi;
    //         dGamma -= PhiTil/d;

    //         data.fEffectivePlasticStrain[index] = plaststrain + fXi*dGamma;
    //         fUniaxialYield(data.fEffectivePlasticStrain[index],fCohesion,fHardening);
    //         PhiTil = sqJ2 - fShearModulus*dGamma + fEta*(p-fBulkModulus*fEtaBar*dGamma)- fXi*fCohesion;
    //     }
    //     if (iter == maxiter){
    //         std::cout << "Problem converging surface\n";
    //         // PanicButton();
    //     }
        
    //     if((sqJ2 - fShearModulus*dGamma)>= 0){
    //         fApex = false;
    //         return dGamma;
    //     } else{
    //         // PanicButton();
    //         //fAlpha and fBeta created on .h
    //         fApex = true;
    //         REAL ptrial = Stress.Trace()/3.;
    //         REAL fCohesion = 0.;
    //         fUniaxialYield(data.fEffectivePlasticStrain[index],fCohesion,fHardening);
    //         REAL r = fCohesion*fBeta - ptrial;
    //         REAL depsilon =0;
    //         //Box 8.10
    //         int maxiter = 100;
    //         int iter = 0;
           
    //         while (fabs(r) > 1.e-5){
    //             iter++;
    //             if (iter == maxiter) break;
    //             REAL d = fAlpha*fBeta*fHardening + fBulkModulus;
    //             depsilon -= r/d;

    //             data.fEffectivePlasticStrain[index] = plaststrain + fAlpha*depsilon;
    //             fUpdatedPressure = ptrial - fBulkModulus*depsilon;
    //             fUniaxialYield(data.fEffectivePlasticStrain[index],fCohesion,fHardening);
    //             r = fBeta*fCohesion - fUpdatedPressure;
    //         }
    //         if (iter == maxiter){
    //             std::cout << "Problem converging apex\n";
    //             PanicButton();
    //         }
    //     }
    // }

    // Return mapping following HYPLAS SUDP (de Souza Neto et al., Boxes 8.8 - 8.10)
    REAL dGamma = 0.;
    REAL EETV = data.fElasticStrain[index].Trace();
    REAL EPBARN = data.fEffectivePlasticStrain[index];
    REAL PT = EETV * fBulkModulus;
    REAL EEVD3=EETV / 3.;
    // Trial deviatoric stress in Voigt order (XX,YY,ZZ,YZ,XZ,XY), on the stack.
    // Same storage/indices as a Tensor3D, accessed through the XX..XY macros.
    Vector6R strial;
    strial.setZero();

    strial[XX] = 2. * fShearModulus * (data.fElasticStrain[index].fXX() - EEVD3);
    strial[YY] = 2. * fShearModulus * (data.fElasticStrain[index].fYY() - EEVD3);
    strial[ZZ] = 2. * fShearModulus * (data.fElasticStrain[index].fZZ() - EEVD3);
    // Shear components of the elastic strain are stored as engineering strains
    strial[XY] = 2. * fShearModulus * (data.fElasticStrain[index].fXY()*0.5);
    strial[XZ] = 2. * fShearModulus * (data.fElasticStrain[index].fXZ()*0.5);
    strial[YZ] = 2. * fShearModulus * (data.fElasticStrain[index].fYZ()*0.5);

    REAL VARJ2T = strial[XY]*strial[XY] + strial[XZ]*strial[XZ] + strial[YZ]*strial[YZ] + .5*(strial[XX]*strial[XX]+strial[YY]*strial[YY]+strial[ZZ]*strial[ZZ]);
    
    REAL fCohesion = 0.;
    fUniaxialYield(EPBARN,fCohesion,fHardening);
        
    REAL SQRJ2T=sqrt(VARJ2T);
    REAL PHI=SQRJ2T+fEta*PT-fXi*fCohesion;
    REAL RES=PHI;
    if (fCohesion != 0.)RES=RES/fabs(fCohesion);

    const REAL tol = 1.e-8;
    const int maxiter = 50;
    // Elastic state by default
    REAL FACTOR = 1.;
    REAL P = PT;
    REAL EPBAR = EPBARN;
    fApex = false;

    if (RES > tol){
        // Return mapping to the smooth portion of the cone (Box 8.9)
        bool converged = false;
        for (int iter = 0; iter < maxiter; iter++){
            REAL DENOM = -fShearModulus-fBulkModulus*fEtaBar*fEta-fXi*fXi*fHardening;
            REAL DDGAMA = -PHI/DENOM;
            dGamma += DDGAMA;
            EPBAR = EPBARN + fXi*dGamma;
            fUniaxialYield(EPBAR,fCohesion,fHardening);
            REAL SQRJ2 = SQRJ2T - fShearModulus*dGamma;
            P = PT-fBulkModulus*fEtaBar*dGamma;
            PHI = SQRJ2+fEta*P-fXi*fCohesion;

            REAL RESNOR = fabs(PHI);
            if (fCohesion != 0) RESNOR = RESNOR/fabs(fCohesion);
            if (RESNOR <= tol){
                converged = true;
                if (SQRJ2 >= 0.){
                    FACTOR = 1.-fShearModulus*dGamma/SQRJ2T;
                } else {
                    // The smooth-cone return is not valid: return to the apex
                    fApex = true;
                }
                break;
            }
        }
        if (!converged){
            std::cout << "DruckerPrager::PlasticMultiplier: return mapping to the cone did not converge\n";
            PanicButton();
        }

        if (fApex){
            // Return mapping to the apex (Box 8.10)
            if (fEta == 0 || fEtaBar == 0){
                PanicButton();
            }
            REAL DEPV = 0.;
            EPBAR = EPBARN;
            fUniaxialYield(EPBAR,fCohesion,fHardening);
            RES = fBeta * fCohesion - PT;
            converged = false;
            for (int iter = 0; iter < maxiter; iter++){
                REAL DENOM=fAlpha*fBeta*fHardening+fBulkModulus;
                REAL DDEPV=-RES/DENOM;
                DEPV=DEPV+DDEPV;
                EPBAR=EPBARN+fAlpha*DEPV;
                fUniaxialYield(EPBAR,fCohesion,fHardening);
                P = PT-fBulkModulus*DEPV;
                RES = fBeta*fCohesion-P;
                REAL RESNOR = fabs(RES);
                if (fCohesion != 0) RESNOR = RESNOR/fabs(fCohesion);
                if (RESNOR <= tol){
                    converged = true;
                    dGamma = DEPV/fEtaBar;
                    FACTOR = 0.;
                    break;
                }
            }
            if (!converged){
                std::cout << "DruckerPrager::PlasticMultiplier: return mapping to the apex did not converge\n";
                PanicButton();
            }
        }
    }

    Stress.fXX() = FACTOR * strial[XX] + P;
    Stress.fYY() = FACTOR * strial[YY] + P;
    Stress.fZZ() = FACTOR * strial[ZZ] + P;
    Stress.fXY() = FACTOR * strial[XY];
    Stress.fXZ() = FACTOR * strial[XZ];
    Stress.fYZ() = FACTOR * strial[YZ];
    
    data.fEffectivePlasticStrain[index] = EPBAR;

    FACTOR = FACTOR/(2.*fShearModulus);
    EEVD3 = P/(fBulkModulus*3.);

    data.fElasticStrain[index].fXX() = FACTOR * strial[XX] + EEVD3;
    data.fElasticStrain[index].fYY() = FACTOR * strial[YY] + EEVD3;
    data.fElasticStrain[index].fZZ() = FACTOR * strial[ZZ] + EEVD3;
    data.fElasticStrain[index].fXY() = FACTOR * strial[XY]*2.;
    data.fElasticStrain[index].fXZ() = FACTOR * strial[XZ]*2.;
    data.fElasticStrain[index].fYZ() = FACTOR * strial[YZ]*2.;

    return dGamma;
}

void DruckerPrager::UpdateStateVariables(int &index, IntPointData &data, Tensor3D &Stress){
    
    return;
    auto strial = Stress.Deviatory();
    Tensor3D epsilonUpdated(strial);
    Tensor3D Ident;
    
    if(fApex){
        Ident.Identity();
        Ident *= fUpdatedPressure;
        Stress = Ident;
    } else {
        strial *= (1. - fShearModulus*data.fPlasticMultiplier[index]/sqrt(Stress.J2()));
        fUpdatedPressure = Stress.Trace()/3. - fBulkModulus*fEtaBar*data.fPlasticMultiplier[index];
        
        Ident.Identity();
        Ident*=fUpdatedPressure;
        Stress = strial + Ident;
    }
    
    epsilonUpdated *= (1. - fShearModulus*data.fPlasticMultiplier[index]/sqrt(Stress.J2()))/(2*fShearModulus);
    epsilonUpdated.fXY() *= 2.;
    epsilonUpdated.fXZ() *= 2.;
    epsilonUpdated.fYZ() *= 2.;
    Ident.Identity();
    Ident *= fUpdatedPressure/(3.*fBulkModulus);
    epsilonUpdated += Ident;
    // epsilonUpdated.fXZ() = 0.;
    // epsilonUpdated.fYZ() = 0.;
    // epsilonUpdated.fZZ() = 0.;
    // fTrialDevStrain = data.fElasticStrain[index].Deviatory();
    data.fElasticStrain[index] = epsilonUpdated;

}   