#include "HierarquicalQuad.h"
#include "HierarquicalOneD.h"

const int HierarquicalQuad::Dimension;
const int HierarquicalQuad::NCornerNodes;
const int HierarquicalQuad::NSides;
const ElementType HierarquicalQuad::ElType;

int HierarquicalQuad::NSideNodes(int side) {
    if(side < 0 || side > 8) PanicButton();
    static int nsidenodes[9] = {1, 1, 1, 1, 2, 2, 2, 2, 4};
    return nsidenodes[side];
}

int HierarquicalQuad::SideNodeLocIndex(int side, int node) {
    if (side < 4 && node == 0) return side;
    if(side >=4 && side < 8 && node < 2) return (side+node)%4;
    if(side == 8 && node < 4) return node;
    std::cout << "HierarquicalQuad::SideNodeIndex inconsistent side or node " << side
            << ' ' << node << std::endl;
    PanicButton();
    return -1;
}

/// returns the total number of shape functions
int HierarquicalQuad::NShapeFunctions(VecInt &orders) {
    
    int nsf_tot = 0;
    for (int is=0; is<NSides; is++) {
        nsf_tot += NShapeFunctions(is, orders[is]);
    }
    
    return nsf_tot;
}

/// returns the number of shape functions associated with a side
int HierarquicalQuad::NShapeFunctions(int side, int order){

    if(order < 1 ) PanicButton();
    
    if(side<4) return 1;//0 a 4

    if(side<8) return (order-1);//4 a 7
    if(side==8) {
        return ((order-1)*(order-1));
    }


    std::cout << "HierarquicalQuad::NShapeFunctions : Wrong side " << side << "\n";
    PanicButton();
    return -1;    
}


void HierarquicalQuad::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    
    int minorder = orders.minCoeff();
    int maxorder = orders.maxCoeff();
    if(minorder < 0) PanicButton();

    if (minorder == 0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }

    phi[0] = 0.25 * (1 - xi[0])*(1 - xi[1]);
    phi[1] = 0.25 * (1 + xi[0])*(1 - xi[1]);
    phi[2] = 0.25 * (1 + xi[0])*(1 + xi[1]);
    phi[3] = 0.25 * (1 - xi[0])*(1 + xi[1]);

    dphi(0,0) = -0.25 * (1. - xi[1]);
    dphi(1,0) = -0.25 * (1. - xi[0]);
    dphi(0,1) =  0.25 * (1. - xi[1]);
    dphi(1,1) = -0.25 * (1. + xi[0]);
    dphi(0,2) =  0.25 * (1. + xi[1]);
    dphi(1,2) =  0.25 * (1. + xi[0]);
    dphi(0,3) = -0.25 * (1. + xi[1]);
    dphi(1,3) =  0.25 * (1. - xi[0]);

    if (maxorder == 1) return;

    // 1D hierarchical functions: [0] = (1-s)/2, [1] = (1+s)/2, [k] = P_k(s)-P_{k-2}(s), k >= 2.
    // Each edge function is the 1D bubble in the local edge parameter s, which runs from node
    // SideNodeLocIndex(side,0) to node SideNodeLocIndex(side,1), times the linear blend that is
    // one on the edge. Its trace is then the bubble of the 1D hierarchical element.
    // Edges 6 (node 2 -> 3) and 7 (node 3 -> 0) run against xi and eta: s = -xi, s = -eta.
    VecInt order1D(3);
    order1D[0] = order1D[1] = 1;
    order1D[2] = maxorder;
    
    int nshape1d = HierarquicalOneD::NShapeFunctions(order1D);
    VecDouble phiX(nshape1d), phiY(nshape1d), phiXr(nshape1d), phiYr(nshape1d);
    MatrixDouble dphiX(1,nshape1d), dphiY(1,nshape1d), dphiXr(1,nshape1d), dphiYr(1,nshape1d);
    VecDouble s(1);
    s[0] =  xi[0]; HierarquicalOneD::Shape(s, phiX,  dphiX,  order1D);
    s[0] =  xi[1]; HierarquicalOneD::Shape(s, phiY,  dphiY,  order1D);
    s[0] = -xi[0]; HierarquicalOneD::Shape(s, phiXr, dphiXr, order1D);
    s[0] = -xi[1]; HierarquicalOneD::Shape(s, phiYr, dphiYr, order1D);

    int count = 4;
    // Side 4: node 0 -> node 1 (eta = -1), s = xi
    for(int j=0; j < NShapeFunctions(4,orders[4]); j++) {
        phi[count] = phiX[2+j]*phiY[0];
        dphi(0,count) = dphiX(0,2+j)*phiY[0];
        dphi(1,count) = phiX[2+j]*dphiY(0,0);
        count++;
    }
    // Side 5: node 1 -> node 2 (xi = 1), s = eta
    for(int j=0; j < NShapeFunctions(5,orders[5]); j++) {
        phi[count] = phiX[1]*phiY[2+j];
        dphi(0,count) = dphiX(0,1)*phiY[2+j];
        dphi(1,count) = phiX[1]*dphiY(0,2+j);
        count++;
    }
    // Side 6: node 2 -> node 3 (eta = 1), s = -xi
    for(int j=0; j < NShapeFunctions(6,orders[6]); j++) {
        phi[count] = phiXr[2+j]*phiY[1];
        dphi(0,count) = -dphiXr(0,2+j)*phiY[1];
        dphi(1,count) = phiXr[2+j]*dphiY(0,1);
        count++;
    }
    // Side 7: node 3 -> node 0 (xi = -1), s = -eta
    for(int j=0; j < NShapeFunctions(7,orders[7]); j++) {
        phi[count] = phiX[0]*phiYr[2+j];
        dphi(0,count) = dphiX(0,0)*phiYr[2+j];
        dphi(1,count) = -phiX[0]*dphiYr(0,2+j);
        count++;
    }
    // Side 8: interior, tensor product of the bubbles (full Q_p space)
    int nbubbles = HierarquicalOneD::NShapeFunctions(2,orders[8]);
    for(int j=0; j < nbubbles; j++) {
        for(int k=0; k < nbubbles; k++) {
            phi[count] = phiX[2+j]*phiY[2+k];
            dphi(0,count) = dphiX(0,2+j)*phiY[2+k];
            dphi(1,count) = phiX[2+j]*dphiY(0,2+k);
            count++;
        }
    }    
}

void HierarquicalQuad::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    PanicButton();
    return;
}

void HierarquicalQuad::Chebyshev(REAL x, int num,MatrixDouble &phi,MatrixDouble &dphi){
    // Quadratic or higher shape functions
    if(num <= 0) return;
    phi.setZero();
    dphi.setZero();
    phi(0,0) = 1.0;
    dphi(0,0) = 0.0;
    if(num == 1) return;
    phi(1,0) = x;
    dphi(0,1) = 1.0;
    int ord;
    // dphi.Print("DphisAntes = ",std::cout,EMathematicaInput);

    for(ord = 2;ord<num;ord++) {
        phi(ord,0) = 2.0*x*phi(ord-1,0) - phi(ord-2,0);
        dphi(0,ord) = 2.0*x*dphi(0,ord-1) + 2.0*phi(ord-1,0) - dphi(0,ord-2);
    }
    // dphi.Print("DphisDepois = ",std::cout,EMathematicaInput);
}



void HierarquicalQuad::Legendre(REAL x, int num,MatrixDouble &phi,MatrixDouble &dphi){
    // Quadratic or higher shape functions
    if(num <= 0) return;
    phi.setZero();
    dphi.setZero();
    phi(0,0) = 1.0;
    dphi(0,0) = 0.0;
    if(num == 1) return;
    phi(1,0) = x;
    dphi(0,1) = 1.0;
    int ord;
    // dphi.Print("DphisAntes = ",std::cout,EMathematicaInput);

    for(ord = 2;ord<=num;ord++) {
        phi(ord,0) = ((2.0*ord-1.0)*x*phi(ord-1,0) - (ord-1.0)*phi(ord-2,0))/ord;
        dphi(0,ord) = dphi(0,ord-2) + (2.0*ord-1.0)*phi(ord-1,0);
    }
    // dphi.Print("DphisDepois = ",std::cout,EMathematicaInput);
}
