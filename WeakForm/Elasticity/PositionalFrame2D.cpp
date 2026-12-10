#include "PositionalFrame2D.h"
#include "IntRule1d.h"

// Same formula (and operation order) as PositionalFrame2D::DoubleContraction, for 2x2 fixed-size matrices
static inline REAL DoubleContraction2(const Matrix2R &A, const Matrix2R &B){
    return A(0,0)*B(0,0) + A(1,0)*B(1,0) + A(0,1)*B(0,1) + A(1,1)*B(1,1);
}


PositionalFrame2D::PositionalFrame2D(int matid, REAL young, REAL base, REAL height) : WeakForm() {
    this->fMatId = matid;
    fDimension = 1;
    fNState = 3;
    fYoungModulus = young;
    fDepth = base;
    fHeight = height;
    this->fType = WeakFormType::kPositionalFrame2D;
};


void PositionalFrame2D::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    if (!data.fNeedsDSol || !data.fNeedsSol){
        data.fNeedsDSol = true;
        data.fDSolDx.resize(fNState,fDimension);
        data.fNeedsSol = true;
        data.fSol.resize(fNState);
    }

    static const IntRule1d ruleEta(4,3);

    //Tangent vector
    Eigen::Matrix<REAL,2,1> normalVersor, normalVersorUp;
    REAL normTangent = sqrt(data.fAxes0(0,0)*data.fAxes0(0,0) + data.fAxes0(1,0)*data.fAxes0(1,0));
    REAL normTangentUp = sqrt(data.fAxes1(0,0)*data.fAxes1(0,0) + data.fAxes1(1,0)*data.fAxes1(1,0));
    normalVersor[0] = -data.fAxes0(1,0)/normTangent;
    normalVersor[1] =  data.fAxes0(0,0)/normTangent;
    normalVersorUp[0] = -data.fAxes1(1,0)/normTangentUp;
    normalVersorUp[1] =  data.fAxes1(0,0)/normTangentUp;
    REAL theta0 = atan2(normalVersor[1],normalVersor[0]);
    // REAL theta1 = atan2(normalVersorUp[1],normalVersorUp[0]);
    REAL theta1 = theta0 + data.fSol[2];

    int nphi = data.fPhi.size();

    //Matrix A0 (initial configuration) and A1 (current configuration)
    MatrixDouble A0(2,2), A1(2,2);
    A0.setZero();
    A1.setZero();

    MatrixDouble A0inv(2,2), E(2,2);
    MatrixDouble DA1DY_beta(2,2), DEDy_beta(2,2), DA1DY_zeta(2,2), DEDy_zeta(2,2);

    for (int eta = 0; eta < ruleEta.NPoints(); eta++){
        REAL coordEta = ruleEta.PointList(eta,0);
        REAL weightEta = ruleEta.WeightList(eta);
        
        ComputeA0A1(data, coordEta, theta0, theta1, A0, A1);
        
        const Matrix2R A0f = A0;
        A0inv = A0f.inverse();
        ComputeGreenStrain(data, A0inv, A1, E);

        //Jacobian value (Equation 6.50)
        REAL J0 = A0(0,0) * A0(1,1) - A0(0,1) * A0(1,0);

        //Saint-Venant_Kirchhoff Stress
        //Equation 6.62 to 6.65)
        const Matrix2R S = fYoungModulus * E;

        const Matrix2R A0invf = A0inv;
        const Matrix2R A1f = A1;
    
        //Terms from the second derivate of matrix A¹ (d²A¹/dtheta_beta dtheta_z)
        for(int alpha = 0; alpha < 3; alpha++){
            for(int beta = 0; beta < nphi; beta++){
                //Equation 6.69, 6.71 and 6.72
                ComputeDA1_DY(data, alpha, theta1, coordEta, beta, A0inv, A1, DA1DY_beta);
                //6.70 or 6.67
                ComputeDE_DY(A0inv, A1, DA1DY_beta, DEDy_beta);
                const Matrix2R DA1DY_betaf = DA1DY_beta;
                const Matrix2R DEDy_betaf = DEDy_beta;

                for (int gama = 0; gama < 3; gama++){
                    for (int zeta = 0; zeta < nphi; zeta++){

                        //Equation 6.69, 6.71 and 6.72
                        ComputeDA1_DY(data, gama, theta1, coordEta, zeta, A0inv, A1, DA1DY_zeta);
                        //6.70 or 6.67
                        ComputeDE_DY(A0inv, A1, DA1DY_zeta, DEDy_zeta);
                        const Matrix2R DA1DY_zetaf = DA1DY_zeta;
                        
                        Matrix2R D2DA1_DY2;
                        D2DA1_DY2.setZero();
                        if (alpha==2 && gama==2){
                            //Equation 6.83 to 6.86
                            D2DA1_DY2(0,0) = 0.5 * fHeight * coordEta * (sin(theta1) * data.fPhi[zeta] * data.fPhi[beta] * data.fDSolDAdim(2,0) 
                                                    - cos(theta1) * (data.fPhi[zeta] * data.fDPhi(0,beta) + data.fPhi[beta] * data.fDPhi(0,zeta)));
                            D2DA1_DY2(1,0) =-0.5 * fHeight * coordEta * (cos(theta1) * data.fPhi[zeta] * data.fPhi[beta] * data.fDSolDAdim(2,0) 
                                                    + sin(theta1) * (data.fPhi[zeta] * data.fDPhi(0,beta) + data.fPhi[beta] * data.fDPhi(0,zeta)));
                            D2DA1_DY2(0,1) = -0.5 * fHeight * (cos(theta1) * data.fPhi[zeta] * data.fPhi[beta]); 
                            D2DA1_DY2(1,1) = -0.5 * fHeight * (sin(theta1) * data.fPhi[zeta] * data.fPhi[beta]);

                        }
                        
                        //Equation 6.81
                        const Matrix2R temp1 = A0invf.transpose() * DA1DY_betaf.transpose() * DA1DY_zetaf * A0invf;
                        const Matrix2R temp2 = A0invf.transpose() * D2DA1_DY2.transpose() * A1f * A0invf;
                        const Matrix2R D2E_DY2 = 0.5 * (temp1 + temp1.transpose() + temp2 + temp2.transpose());

                        //Equation 6.79
                        const Matrix2R DSDy = fYoungModulus * DEDy_zeta;

                        //Equation 6.76
                        REAL DSDYcDEDy = DoubleContraction2(DSDy,DEDy_betaf);
                        REAL ScD2EDY2 = DoubleContraction2(S,D2E_DY2);                  

                        int j = 3 * (beta) + alpha;
                        int i = 3 * (zeta) + gama;

                        Stiffness(i,j) += (DSDYcDEDy+ScD2EDY2) * fDepth * weightEta * J0 * data.fWeight;                        
                    }
                }
            }
        } 
    }
}

void PositionalFrame2D::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){

    auto force = fForceFunction;
    VecDouble forcingF(3);
    forcingF.setZero();
    VecDouble x_ = data.fX;
    if (force) force(x_,forcingF);

    static const IntRule1d ruleEta(4,3);

    //Tangent vector
    Eigen::Matrix<REAL,2,1> normalVersor;
    REAL normTangent = sqrt(data.fAxes0(0,0)*data.fAxes0(0,0) + data.fAxes0(1,0)*data.fAxes0(1,0));
    REAL normTangentUp = sqrt(data.fAxes1(0,0)*data.fAxes1(0,0) + data.fAxes1(1,0)*data.fAxes1(1,0));
    normalVersor[0] = -data.fAxes0(1,0)/normTangent;
    normalVersor[1] =  data.fAxes0(0,0)/normTangent;
    REAL theta0 = atan2(normalVersor[1],normalVersor[0]);
    // REAL theta1 = atan2(normalVersorUp[1],normalVersorUp[0]);
    REAL theta1 = theta0 + data.fSol[2];
    
    int nphi = data.fPhi.size();

    //Matrix A0 (initial configuration) and A1 (current configuration)
    MatrixDouble A0(2,2), A1(2,2);
    A0.setZero();
    A1.setZero();

    // 2x2 work matrices passed to the helpers (MatrixDouble interface), allocated
    // once per call and reused inside the loops
    MatrixDouble A0inv(2,2), E(2,2), DA1DY_beta(2,2), DEDy(2,2);
    
    for (int eta = 0; eta < ruleEta.NPoints(); eta++){
        REAL coordEta = ruleEta.PointList(eta,0);
        REAL weightEta = ruleEta.WeightList(eta);
        
        ComputeA0A1(data, coordEta, theta0, theta1, A0, A1);
    
        const Matrix2R A0f = A0;
        A0inv = A0f.inverse();

        ComputeGreenStrain(data, A0inv, A1, E);

        //Jacobian value (Equation 6.50)
        REAL J0 = A0(0,0) * A0(1,1) - A0(0,1) * A0(1,0);

        //Saint-Venant_Kirchhoff Stress
        //Equation 6.62 to 6.65)
        const Matrix2R S = fYoungModulus * E;

        //Terms from the second derivate of matrix A¹ (d²A¹/dtheta_beta dtheta_z)
        for(int alpha = 0; alpha < 3; alpha++){
            for(int beta = 0; beta < nphi; beta++){
                //Equation 6.69, 6.71 and 6.72
                ComputeDA1_DY(data, alpha, theta1, coordEta, beta, A0inv, A1, DA1DY_beta);
                
                //6.70 or 6.67
                ComputeDE_DY(A0inv, A1, DA1DY_beta, DEDy);

                int i = 3 * (beta) + alpha;
                const Matrix2R DEDyf = DEDy;
                REAL ScDEDY = DoubleContraction2(S,DEDyf);

                Rhs[i] -= (ScDEDY + forcingF[alpha]) * weightEta * J0 * data.fWeight * fDepth;
            }
        } 
    }
};

void PositionalFrame2D::ComputeError(IntPointData &data, VecDouble &errors){
    std::cout << "Not implemented yet\n";
    PanicButton();
}

int PositionalFrame2D::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Displacement",name.c_str()))           return 1;
    if(!strcmp("Rotation",name.c_str()))               return 2;
    if(!strcmp("ExactDisplacement",name.c_str()))      return 3;
    if(!strcmp("ExactRotation",name.c_str()))          return 4;
    if(!strcmp("ShearForce",name.c_str()))             return 5;
    if(!strcmp("BendingMoment",name.c_str()))          return 6;
    if(!strcmp("Load",name.c_str()))                   return 7;

    std::cout << "Post Process variable not implemented \n";
    PanicButton();
    return -1;
};

int PositionalFrame2D::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
        return 3;
    case 3:
    case 5:
    case 2:
    case 4:
    case 6:
    case 7:
        return 1;

    default:
        PanicButton();
        return -1;
    }
};

void PositionalFrame2D::Solution(IntPointData &data, int var, VecDouble &Sol) {

    auto force = fForceFunction;
    VecDouble forcingF(3);
    VecDouble x_ = data.fX;
    if (force) force(x_,forcingF);

    VecDouble phi,dphi,d2phi,d3phi;
    
    //Displacement
    if (var == 1){
        Sol[0] = data.fSol[0];
        Sol[1] = data.fSol[1];
        return;
    };

    //Rotation
    if (var == 2){
        Sol[0] = data.fSol[2];
        return;
    };

}; 

void PositionalFrame2D::ComputeA0A1(IntPointData &data, REAL coordEta, REAL &theta0, REAL &theta1, MatrixDouble &A0, MatrixDouble &A1){
    REAL dTheta0Dxi = 0.;

    //TODO: the following code works to straigt bars. Please implement the computation of theta_0 in the beggining of the analysis to ensure curved bars will be properly computed.
    for (int i = 0; i < data.fPhi.size(); i++){
        dTheta0Dxi += data.fDPhi(0,i) * theta0;
    }

    //Initial configuration mapping gradient (Equation 6.35 to 6.38)
    A0(0,0) = data.fAxes0(0,0) - 0.5 * fHeight * coordEta * sin(theta0) * dTheta0Dxi;
    A0(0,1) = 0.5 * fHeight * cos(theta0);
    A0(1,0) = data.fAxes0(1,0) + 0.5 * fHeight * coordEta * cos(theta0) * dTheta0Dxi;
    A0(1,1) = 0.5 * fHeight * sin(theta0);

    //Current configuration mapping gradient (Equation 6.39 to 6.42)
    A1(0,0) = data.fAxes1(0,0) - 0.5 * fHeight * coordEta * sin(theta1) * data.fDSolDAdim(2,0);
    A1(0,1) = 0.5 * fHeight * cos(theta1);
    A1(1,0) = data.fAxes1(1,0) + 0.5 * fHeight * coordEta * cos(theta1) * data.fDSolDAdim(2,0);
    A1(1,1) = 0.5 * fHeight * sin(theta1);

    data.fJacA0 = A0.determinant();

}

void PositionalFrame2D::ComputeGreenStrain(IntPointData &data, MatrixDouble &A0inv, MatrixDouble &A1, MatrixDouble &E){
    //Cauchy_Green Stretching (Equation 6.46)
    const Matrix2R A1f = A1;
    const Matrix2R A0invf = A0inv;
    const Matrix2R A = A1f * A0invf;
    REAL detA = A.determinant();    
    //Green Deformation
    const Matrix2R Identity = Matrix2R::Identity();
    E = 0.5 * (A.transpose()*A - Identity);
}

void PositionalFrame2D::ComputeDA1_DY(IntPointData &data, int &direction, REAL &theta1, REAL &coordEta, int &beta, MatrixDouble &A0inv, MatrixDouble &A1, MatrixDouble &DA1_DY){
    DA1_DY.setZero();
    switch (direction){
    case 0:
        DA1_DY(0,0) = data.fDPhi(0, beta);
        break;
    case 1:
        DA1_DY(1,0) = data.fDPhi(0, beta);
        break;
    case 2:
        DA1_DY(0,0) = -0.5 * fHeight * coordEta * 
                            cos(theta1) * data.fPhi[beta] * data.fDSolDAdim(2,0) 
                            -0.5 * fHeight * coordEta *
                            sin(theta1) * data.fDPhi(0, beta);
        DA1_DY(1,0) = -0.5 * fHeight * coordEta * 
                            sin(theta1) * data.fPhi[beta] * data.fDSolDAdim(2,0) 
                            +0.5 * fHeight * coordEta *
                            cos(theta1) * data.fDPhi(0, beta);
        DA1_DY(0,1) = -0.5 * fHeight * (sin(theta1) * data.fPhi[beta]); 
        DA1_DY(1,1) =  0.5 * fHeight * (cos(theta1) * data.fPhi[beta]);
        break;
    
    default:
        PanicButton();
        break;
    }
}

void PositionalFrame2D::ComputeDE_DY(MatrixDouble &A0inv, MatrixDouble &A1, MatrixDouble &DA1_DY, MatrixDouble &DE_DY){
    const Matrix2R A0invf = A0inv;
    const Matrix2R A1f = A1;
    const Matrix2R DA1_DYf = DA1_DY;
    DE_DY = 0.5 * (A0invf.transpose() * DA1_DYf.transpose() * A1f * A0invf 
                 + A0invf.transpose() * A1f.transpose() * DA1_DYf * A0invf);
}


REAL PositionalFrame2D::DoubleContraction(const MatrixDouble &A, const MatrixDouble &B){
    return A(0,0)*B(0,0) + A(1,0)*B(1,0) + A(0,1)*B(0,1) + A(1,1)*B(1,1);
}