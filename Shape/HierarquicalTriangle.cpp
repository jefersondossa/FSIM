#include "HierarquicalTriangle.h"
#include "HierarquicalOneD.h"

const int HierarquicalTriangle::Dimension;
const int HierarquicalTriangle::NCornerNodes;
const int HierarquicalTriangle::NSides;
const ElementType HierarquicalTriangle::ElType;

int HierarquicalTriangle::NSideNodes(int side) {
    if(side < 0 || side > 6) PanicButton();
    static int nsidenodes[7] = {1, 1, 1, 2, 2, 2, 3};
    return nsidenodes[side];
}

int HierarquicalTriangle::SideNodeLocIndex(int side, int node) {
    if(side<3 && node == 0) return side;
    if(side>=3 && side<6 && node <2) return (side-3+node) %3;
    if(side==6 && node <3) return node;
    std::cout << "HierarquicalTriangle::SideNodeIndex inconsistent side or node " << side
            << ' ' << node << std::endl;
    PanicButton();
    return -1;
}

/// returns the total number of shape functions
int HierarquicalTriangle::NShapeFunctions(VecInt &orders) {
    int nsf_tot = 0;
    for (int is=0; is<NSides; is++) {
        nsf_tot += NShapeFunctions(is, orders[is]);
    }
    
    return nsf_tot;
}

/// returns the number of shape functions associated with a side
int HierarquicalTriangle::NShapeFunctions(int side, int order){

    if(order < 1 ) PanicButton();
    
    if(side<3) return 1;//0 a 2 -> Nodes

    if(side<6) return (order-1);//3 a 5 -> Edges
    if(side==6) {
        return ((order-2)*(order-1)/2);//6 -> Face
    }

    std::cout << "HierarquicalTriangle::NShapeFunctions : Wrong side " << side << "\n";
    PanicButton();
    return -1;    
}


namespace {
/// Legendre polynomials P_n(x) and their first and second derivatives, n = 0..num
void LegendreD2(REAL x, int num, VecDouble &P, VecDouble &dP, VecDouble &d2P){
    P.setZero(num+1); dP.setZero(num+1); d2P.setZero(num+1);
    P[0] = 1.;
    if (num == 0) return;
    P[1] = x;
    dP[1] = 1.;
    for (int n = 2; n <= num; n++){
        P[n]   = ((2.*n-1.)*x*P[n-1] - (n-1.)*P[n-2])/n;
        dP[n]  = dP[n-2]  + (2.*n-1.)*P[n-1];
        d2P[n] = d2P[n-2] + (2.*n-1.)*dP[n-1];
    }
}
} // namespace

void HierarquicalTriangle::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    int minorder = orders.minCoeff();
    int maxorder = orders.maxCoeff();
    if(minorder < 0) PanicButton();

    if (minorder == 0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }   
    
    // Barycentric coordinates: node 0 -> lambda0, node 1 -> lambda1 = xi, node 2 -> lambda2 = eta
    const REAL lambda[3] = {1. - xi[0] - xi[1], xi[0], xi[1]};
    const REAL dlambda[3][2] = {{-1.,-1.},{1.,0.},{0.,1.}};

    for (int i = 0; i < 3; i++){
        phi[i] = lambda[i];
        dphi(0,i) = dlambda[i][0];
        dphi(1,i) = dlambda[i][1];
    }
    if (maxorder == 1) return;

    VecDouble P, dP, d2P;
    int count = 3;

    // Edges 3: node 0 -> 1, 4: node 1 -> 2, 5: node 2 -> 0.
    // phi_k = la*lb*psi_k(s), s = lb - la in [-1,1] runs from node a to node b, with
    // psi_k(s) = -4(2k-1)/(k(k-1)) P'_{k-1}(s), so that on the edge (la + lb = 1)
    //   phi_k = (1-s^2)/4 psi_k(s) = P_k(s) - P_{k-2}(s),
    // the bubble of the 1D hierarchical element. phi_k vanishes on the other two edges.
    for (int side = 3; side < 6; side++){
        const int nedge = NShapeFunctions(side, orders[side]);
        if (nedge == 0) continue;
        const int a = SideNodeLocIndex(side,0);
        const int b = SideNodeLocIndex(side,1);
        const REAL sv = lambda[b] - lambda[a];
        const REAL ds[2] = {dlambda[b][0]-dlambda[a][0], dlambda[b][1]-dlambda[a][1]};
        const REAL blend = lambda[a]*lambda[b];
        REAL dblend[2];
        for (int d = 0; d < 2; d++) dblend[d] = dlambda[a][d]*lambda[b] + lambda[a]*dlambda[b][d];

        LegendreD2(sv, nedge, P, dP, d2P); // degrees up to k-1 = nedge
        for (int j = 0; j < nedge; j++){
            const int k = j + 2;
            const REAL c = -4.*(2.*k-1.)/(k*(k-1.));
            const REAL psi = c*dP[k-1];
            const REAL dpsi = c*d2P[k-1];
            phi[count] = blend*psi;
            for (int d = 0; d < 2; d++) dphi(d,count) = dblend[d]*psi + blend*dpsi*ds[d];
            count++;
        }
    }

    // Interior (side 6), order p >= 3: phi = l0*l1*l2 * P_i(l1-l0) * P_j(2*l2-1), i+j <= p-3,
    // ordered by the degree i+j so that the space is hierarchical.
    const int p = orders[6];
    if (p >= 3){
        const REAL B = lambda[0]*lambda[1]*lambda[2];
        REAL dB[2];
        for (int d = 0; d < 2; d++){
            dB[d] = dlambda[0][d]*lambda[1]*lambda[2] + lambda[0]*dlambda[1][d]*lambda[2]
                  + lambda[0]*lambda[1]*dlambda[2][d];
        }
        const REAL u = lambda[1] - lambda[0];
        const REAL du[2] = {dlambda[1][0]-dlambda[0][0], dlambda[1][1]-dlambda[0][1]};
        const REAL v = 2.*lambda[2] - 1.;
        const REAL dv[2] = {2.*dlambda[2][0], 2.*dlambda[2][1]};

        VecDouble Pu, dPu, d2Pu, Pv, dPv, d2Pv;
        LegendreD2(u, p-3, Pu, dPu, d2Pu);
        LegendreD2(v, p-3, Pv, dPv, d2Pv);
        for (int n = 0; n <= p-3; n++){
            for (int i = 0; i <= n; i++){
                const int j = n - i;
                phi[count] = B*Pu[i]*Pv[j];
                for (int d = 0; d < 2; d++){
                    dphi(d,count) = dB[d]*Pu[i]*Pv[j] + B*dPu[i]*du[d]*Pv[j] + B*Pu[i]*dPv[j]*dv[d];
                }
                count++;
            }
        }
    }
}

void HierarquicalTriangle::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    PanicButton();
    return;
}
