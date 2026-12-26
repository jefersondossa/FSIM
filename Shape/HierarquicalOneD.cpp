#include "HierarquicalOneD.h"
#include "HierarquicalTools.h"

const int HierarquicalOneD::Dimension;
const int HierarquicalOneD::NCornerNodes;
const int HierarquicalOneD::NSides;
const ElementType HierarquicalOneD::ElType;

int HierarquicalOneD::NSideNodes(int side) {
    if(side < 0 || side > 2) PanicButton();
    static int nsidenodes[3] = {1, 1, 2};
    return nsidenodes[side];
}

int HierarquicalOneD::SideNodeLocIndex(int side, int node) {
    if (side < 2 && node == 0) return side;
    if (side == 2 && node < 2) return node;
    std::cout << "HierarquicalOneD::SideNodeIndex inconsistent side or node " << side
            << ' ' << node << std::endl;
    PanicButton();
    return -1;
}

/// returns the total number of shape functions
int HierarquicalOneD::NShapeFunctions(VecInt &orders) {
    
    int nsf_tot = 0;
    for (int is=0; is<NSides; is++) {
        nsf_tot += NShapeFunctions(is, orders[is]);
    }
    
    return nsf_tot;
}

/// returns the number of shape functions associated with a side
int HierarquicalOneD::NShapeFunctions(int side, int order){
    
    if (order == 0){
        if (side == 2){
            return 1;
        } else {
            return 0;
        }
    }
    if(order < 0 ) PanicButton();
    switch (side)
    {
    case 0:
        return 1;
        break;
    case 1:
        return 1;
        break;
    case 2:
        return order-1;
        break;
    
    default:
        std::cout << "Shape1d::NShapeFunctions : Wrong side " << side << "\n";
        PanicButton();
        return -1;
        break;
    }
    return -1;
}


void HierarquicalOneD::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    VecInt ids(2);
    ids << 0, 1;
    Shape(xi, phi, dphi, orders, ids);
}

void HierarquicalOneD::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids) {
    if(orders[0]==0 && orders[1]==0 && orders[2]==0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }

    phi[0] = (1 - xi[0]) / 2.;
    phi[1] = (1 + xi[0]) / 2.;

    dphi(0,0) = -0.5;
    dphi(0,1) =  0.5;

    // Bubbles b_k(s), with s running from the corner with the smaller global index
    if (orders[2] >= 2) {
        const REAL sign = ids[0] < ids[1] ? 1. : -1.;
        VecDouble b, db;
        Hierarquical::Bubbles(sign*xi[0], orders[2], b, db);
        for(int k=2; k<=orders[2]; k++) {
            phi[k] = b[k];
            dphi(0,k) = sign*db[k];
        }
    }
}

void HierarquicalOneD::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    PanicButton();
    return;
}

void HierarquicalOneD::Chebyshev(REAL x, int num,MatrixDouble &phi,MatrixDouble &dphi){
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



void HierarquicalOneD::Legendre(REAL x, int num,MatrixDouble &phi,MatrixDouble &dphi){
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
