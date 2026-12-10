#include "ElasticTruss.h"
#include "Element.h"

ElasticTruss::ElasticTruss(int matid, int dim, REAL young, REAL area) : WeakForm() {
    this->fMatId = matid;
    fDimension = dim;
    fNState = dim;
    fYoungModulus = young;
    fArea = area;
    this->fType = WeakFormType::kElasticTruss;
};


// Fills the unit tangent vector of the (straight) truss axis, t[d] = dx_d/dxi / |dx/dxi|,
// for the first dim spatial components (the others are set to zero).
static inline void TrussTangent(const IntPointData &data, int dim, Vector3R &t){
    t.setZero();
    for (int d = 0; d < dim; d++) t[d] = data.fAxes0(d,0) / data.fJacA0;
}

void ElasticTruss::ComputeStiffness(int &index, IntPointData &data, MatrixDouble &Stiffness){
    if (!data.fNeedsDSol || !data.fNeedsSol){
        data.fNeedsDSol = true;
        data.fDSolDx.resize(fNState,fDimension);
        data.fNeedsSol = true;
        data.fSol.resize(fNState);
    }
    
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    int nphi = data.fPhi.size();
    REAL elementLenght = 2.*data.fJacA0;
    REAL K = fYoungModulus * fArea / elementLenght;

    const int ndof = fDimension*nphi;
    if (ndof > kMaxStrainCols){
        std::cout << "ElasticTruss::ComputeStiffness: increase kMaxStrainCols (DenseEigen.h)\n";
        PanicButton();
    }
    Vector3R t;
    TrussTangent(data, fDimension, t);

    // Global strain-displacement vector: b[fDimension*j+d] = t[d] * dphi_j/ds
    // (axial strain = b . u), so K = EA * b b^T * WJ
    Eigen::Matrix<REAL, Eigen::Dynamic, 1, Eigen::ColMajor, kMaxStrainCols, 1> b(ndof);
    for (int j = 0; j < nphi; j++){
        for (int d = 0; d < fDimension; d++){
            b[fDimension*j+d] = t[d]*data.fDPhiX0(0,j);
        }
    }
    const Eigen::Matrix<REAL, Eigen::Dynamic, 1, Eigen::ColMajor, kMaxStrainCols, 1> bs = b * (WJ * elementLenght * K);
    Stiffness.topLeftCorner(ndof, ndof).noalias() += b * bs.transpose();

}

void ElasticTruss::ComputeExternalForce(int &index, IntPointData &data, VecDouble &Rhs){
    int nphi = data.fPhi.size();
    REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
    if (!fForceFunction) return;
    VecDouble forcingF(fDimension);
    forcingF.setZero();
    VecDouble x_ = data.fX;
    fForceFunction(x_,forcingF);

    for (int i = nphi; i--; ){
        REAL shapeFi = data.fPhi[i];
        for (int d = 0; d < fDimension; d++){
            REAL F = forcingF[d] * shapeFi;
            Rhs[fDimension*i+d] += F * WJ;
        }
    };
}

void ElasticTruss::ComputeResidual(int &index, IntPointData &data, VecDouble &Rhs){

    int nphi = data.fPhi.size();
    const int ndof = fDimension*nphi;
    if (ndof > kMaxStrainCols){
        std::cout << "ElasticTruss::ComputeResidual: increase kMaxStrainCols (DenseEigen.h)\n";
        PanicButton();
    }

    // Legacy 2D term, kept unchanged: it vanishes when the solution is zero (as in
    // the single linear solve this weak form is used with), but it is NOT the
    // internal force (-b * EA * (b . u)). It is not extended to 1D/3D.
    if (fDimension == 2){
        REAL WJ = data.fWeight * data.fJacA0 * data.fWeightFunction[index];
        REAL elementLenght = 2.*data.fJacA0;
        REAL K = fYoungModulus * fArea / elementLenght;
        REAL cosa = data.fAxes0(0,0) / data.fJacA0;
        REAL sina = data.fAxes0(1,0) / data.fJacA0;
        const REAL solWJ = (-data.fDSolDx(1,0)*sina) * (WJ * elementLenght * K);
        for (int j = 0; j < nphi; j++){
            Rhs[2*j  ] += cosa*data.fDPhiX0(0,j) * solWJ;
            Rhs[2*j+1] += sina*data.fDPhiX0(0,j) * solWJ;
        }
    }

    //External force
    ComputeExternalForce(index,data,Rhs);
    // std::cout << "RHS = " << Rhs << std::endl;
    
};

void ElasticTruss::ComputeError(IntPointData &data, VecDouble &errors){
    std::cout << "Not implemented yet\n";
    PanicButton();

    // int index = 0;
    // errors.resize(3);
    // errors.setZero();
    // int DIM = this->Mesh()->Dimension();
    // int DEG = this->Mesh()->GetDefaultOrder();

    // IntegQuadrature nQuad(DIM,DEG);

    // MatrixDouble dphi_dx(tshape::NElNodes,DIM);
    // MatrixDouble ainv_(DIM,DIM);
    // VecDouble xsi(DIM);

    // auto exactSol = this->Mesh()->getProblemParameters().getExactSolution();
    // if (!exactSol) PanicButton();

    // for(int it = 0; it < nQuad.getNumberOfIntegrationPoints(); it++){

    //     //Defines the integration points adimentional coordinates
    //     for (int i = DIM; i--; ) xsi[i] = nQuad.PointList(index,i);

    //     //Returns the quadrature integration weight
    //     data.fWeight = nQuad.WeightList(index);

    //     //Computes the jacobian matrix
    //     this->ComputeJacobian(index);
                    
    //     this->ComputeSpatialDerivatives();
        
    //     VecDouble uMEF_(DIM);
    //     this->interpolateSolution(index, uMEF_);
    //     MatrixDouble du_dxMEF(DIM,DIM);
    //     this->interpolateSolDerivatives(du_dxMEF);
        
    //     VecDouble u_(DIM);
    //     MatrixDouble gradU(DIM,DIM);

    //     VecDouble x_ = this->getIntegPointCoordinatesValue(index);
        
    //     exactSol(x_,u_,gradU);

    //     //Consider Arlequin weight function
    //     u_ *= this->getIntegPointWeightFunction(index);
    //     gradU *= this->getIntegPointWeightFunction(index);
    //     uMEF_ *= this->getIntegPointWeightFunction(index);
    //     du_dxMEF *= this->getIntegPointWeightFunction(index);

    //     //L2 displacement
    //     errors[0] += ((u_[0]-uMEF_[0])*(u_[0]-uMEF_[0]) + (u_[1]-uMEF_[1])*(u_[1]-uMEF_[1]))
    //                   * data.fWeight * data.fJacA0 ;
        

    //     // std::cout << "Stress and Energy norms not implemented yet\n";
    //     // //Semi H1 state variable
    //     // for (int m = DIM; m--; ){
    //     //     errors[1] += (gradU[m]-du_dxMEF(0,m))* (gradU[m]-du_dxMEF(0,m)) * weight_ * djac_;
    //     // }

    //     index++;        
    // }; 

    // //H1 state variable
    // errors[2] = errors[0]+errors[1];
}

int ElasticTruss::VariableIndex(const std::string &name) const{
    
    if(!strcmp("Displacement",name.c_str()))           return 1;
    if(!strcmp("Stress",name.c_str()))           return 2;
    if(!strcmp("Strain",name.c_str()))           return 6;
    if(!strcmp("AxialForce",name.c_str()))           return 7;
    if(!strcmp("ExactDisplacement",name.c_str()))      return 3;
    
    // std::cout << "Post Process variable not implemented \n";
    // PanicButton();
    return -1;
};

int ElasticTruss::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
    case 3:
        return 3;
    case 2:
    case 6:
    case 7:
        return 1;

    default:
        // PanicButton();
        return -1;
    }
};

void ElasticTruss::Solution(IntPointData &data, int var, VecDouble &Sol) {

    Vector3R t;
    TrussTangent(data, fDimension, t);

    // Axial strain from the two vertex nodes: (u_1 - u_0) . t / L
    auto &connect = data.fElement->getConnectivity();
    REAL elementLenght = 2.*data.fJacA0;
    REAL strain = 0.;
    for (int d = 0; d < fDimension; d++){
        strain += (connect[1]->GetSolution(d)-connect[0]->GetSolution(d))*t[d]/elementLenght;
    }

    //Displacement
    if (var == 1){
        for (int d = 0; d < 3; d++) Sol[d] = d < fDimension ? data.fSol[d] : 0.;
        return;
    };

    //NormalStress
    if (var == 2){
        Sol[0] = fYoungModulus * strain;
        return;
    };
    // Strain
    if (var == 6){
        Sol[0] = strain;
        return;
    }

    // Axial Force
    if (var == 7){
        Sol[0] = fYoungModulus * fArea * strain;
        return;
    }

    VecDouble forcingF(fDimension);
    VecDouble x_ = data.fX;
    if (fForceFunction) fForceFunction(x_,forcingF);

    VecDouble disp(fDimension);
    MatrixDouble gradDisp(fDimension,3);
    if (fExactSol) fExactSol(x_,disp,gradDisp);

    //Exact Displacement
    if (var == 3){
        for (int d = 0; d < 3; d++) Sol[d] = d < fDimension ? disp[d] : 0.;
        return;
    };
}; 

MatrixDouble &ElasticTruss::ConstitutiveMatrix(){
    fConstitutive.resize(1,1);
    fConstitutive(0,0) = fYoungModulus;
    return fConstitutive;
}
