#include "HierarquicalTriangle.h"
#include "HierarquicalOneD.h"
#include "HierarquicalTools.h"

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


void HierarquicalTriangle::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    VecInt ids(3);
    ids << 0, 1, 2;
    Shape(xi, phi, dphi, orders, ids);
}

void HierarquicalTriangle::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids) {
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
    static const REAL dlambda[3][2] = {{-1.,-1.},{1.,0.},{0.,1.}};

    for (int i = 0; i < 3; i++){
        phi[i] = lambda[i];
        dphi(0,i) = dlambda[i][0];
        dphi(1,i) = dlambda[i][1];
    }
    if (maxorder == 1) return;

    VecDouble P, dP, d2P, Q, dQ, d2Q;
    int count = 3;

    // Edges 3: 0-1, 4: 1-2, 5: 2-0. With lo/hi the corners of smaller/larger global index,
    // phi_k = l_lo*l_hi*psi_k(l_hi - l_lo); on the edge it equals the 1D bubble b_k(s),
    // s running from lo to hi, and it vanishes on the other two edges.
    for (int side = 3; side < 6; side++){
        const int nedge = NShapeFunctions(side, orders[side]);
        if (nedge == 0) continue;
        int a, b;
        Hierarquical::OrientEdge(SideNodeLocIndex(side,0), SideNodeLocIndex(side,1), ids, a, b);
        const REAL sv = lambda[b] - lambda[a];
        const REAL blend = lambda[a]*lambda[b];
        VecDouble psi, dpsi;
        Hierarquical::EdgeKernels(sv, nedge+1, psi, dpsi);
        for (int k = 2; k <= nedge+1; k++){
            phi[count] = blend*psi[k];
            for (int d = 0; d < 2; d++){
                const REAL dblend = dlambda[a][d]*lambda[b] + lambda[a]*dlambda[b][d];
                dphi(d,count) = dblend*psi[k] + blend*dpsi[k]*(dlambda[b][d] - dlambda[a][d]);
            }
            count++;
        }
    }

    // Interior (side 6), p >= 3: with the corners sorted by global index (a,b,c),
    // phi = la*lb*lc * P_i(lb-la) * P_j(2*lc-1), i+j <= p-3, ordered by degree i+j
    const int p = orders[6];
    if (p >= 3){
        const std::array<int,3> v = Hierarquical::OrientTriangle(0,1,2,ids);
        const int a = v[0], b = v[1], c = v[2];
        const REAL B = lambda[a]*lambda[b]*lambda[c];
        REAL dB[2], du[2], dv[2];
        for (int d = 0; d < 2; d++){
            dB[d] = dlambda[a][d]*lambda[b]*lambda[c] + lambda[a]*dlambda[b][d]*lambda[c]
                  + lambda[a]*lambda[b]*dlambda[c][d];
            du[d] = dlambda[b][d] - dlambda[a][d];
            dv[d] = 2.*dlambda[c][d];
        }
        Hierarquical::Legendre(lambda[b] - lambda[a], p-3, P, dP, d2P);
        Hierarquical::Legendre(2.*lambda[c] - 1., p-3, Q, dQ, d2Q);
        for (int n = 0; n <= p-3; n++){
            for (int i = 0; i <= n; i++){
                const int j = n - i;
                phi[count] = B*P[i]*Q[j];
                for (int d = 0; d < 2; d++){
                    dphi(d,count) = dB[d]*P[i]*Q[j] + B*dP[i]*du[d]*Q[j] + B*P[i]*dQ[j]*dv[d];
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
