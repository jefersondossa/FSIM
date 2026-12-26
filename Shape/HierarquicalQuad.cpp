#include "HierarquicalQuad.h"
#include "HierarquicalOneD.h"
#include "HierarquicalTools.h"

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
    VecInt ids(4);
    ids << 0, 1, 2, 3;
    Shape(xi, phi, dphi, orders, ids);
}

void HierarquicalQuad::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids) {
    
    int minorder = orders.minCoeff();
    int maxorder = orders.maxCoeff();
    if(minorder < 0) PanicButton();

    if (minorder == 0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }

    // Reference coordinates of the corners
    static const REAL c[4][2] = {{-1.,-1.},{1.,-1.},{1.,1.},{-1.,1.}};

    for (int i = 0; i < 4; i++){
        const REAL lx = 0.5*(1. + c[i][0]*xi[0]), ly = 0.5*(1. + c[i][1]*xi[1]);
        phi[i] = lx*ly;
        dphi(0,i) = 0.5*c[i][0]*ly;
        dphi(1,i) = 0.5*c[i][1]*lx;
    }
    if (maxorder == 1) return;

    VecDouble b, db, bt, dbt;
    int count = 4;

    // Edges 4..7 (corners side-4 -> side-3): phi = b_k(s) * (linear blend equal to one on the edge),
    // s running from the corner with the smaller global index
    for (int side = 4; side < 8; side++){
        const int nedge = NShapeFunctions(side, orders[side]);
        if (nedge == 0) continue;
        int lo, hi;
        Hierarquical::OrientEdge(SideNodeLocIndex(side,0), SideNodeLocIndex(side,1), ids, lo, hi);
        const int d = (c[lo][0] != c[hi][0]) ? 0 : 1; // edge direction
        const int o = 1 - d;                           // other direction
        const REAL s = c[hi][d]*xi[d];
        const REAL L = 0.5*(1. + c[lo][o]*xi[o]);
        Hierarquical::Bubbles(s, nedge+1, b, db);
        for (int k = 2; k <= nedge+1; k++){
            phi[count] = b[k]*L;
            dphi(d,count) = db[k]*c[hi][d]*L;
            dphi(o,count) = b[k]*0.5*c[lo][o];
            count++;
        }
    }

    // Interior (side 8): b_i(s) b_j(t), i,j = 2..p, with the face axes of OrientQuad
    const int p = orders[8];
    if (p >= 2){
        const std::array<int,3> f = Hierarquical::OrientQuad({0,1,2,3}, ids);
        REAL gs[2], gt[2];
        for (int k = 0; k < 2; k++){
            gs[k] = 0.5*(c[f[1]][k] - c[f[0]][k]);
            gt[k] = 0.5*(c[f[2]][k] - c[f[0]][k]);
        }
        const REAL s = gs[0]*xi[0] + gs[1]*xi[1];
        const REAL t = gt[0]*xi[0] + gt[1]*xi[1];
        Hierarquical::Bubbles(s, p, b, db);
        Hierarquical::Bubbles(t, p, bt, dbt);
        for (int i = 2; i <= p; i++){
            for (int j = 2; j <= p; j++){
                phi[count] = b[i]*bt[j];
                for (int k = 0; k < 2; k++) dphi(k,count) = db[i]*gs[k]*bt[j] + b[i]*dbt[j]*gt[k];
                count++;
            }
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
