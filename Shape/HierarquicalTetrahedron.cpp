#include "HierarquicalTetrahedron.h"
#include "HierarquicalTools.h"

const int HierarquicalTetrahedron::Dimension;
const int HierarquicalTetrahedron::NCornerNodes;
const int HierarquicalTetrahedron::NEdges;
const int HierarquicalTetrahedron::NFaces;
const int HierarquicalTetrahedron::NVolumes;
const int HierarquicalTetrahedron::NSides;
const ElementType HierarquicalTetrahedron::ElType;

namespace {
// Sides: 0-3 corners, 4-9 edges, 10-13 faces, 14 interior
const int kEdges[6][2] = {{0,1},{1,2},{2,0},{0,3},{1,3},{2,3}};
const int kFaces[4][3] = {{0,1,2},{0,1,3},{1,2,3},{0,2,3}};
}

int HierarquicalTetrahedron::NSideNodes(int side) {
    if (side < 0 || side >= NSides) PanicButton();
    if (side < 4) return 1;
    if (side < 10) return 2;
    if (side < 14) return 3;
    return 4;
}

int HierarquicalTetrahedron::SideNodeLocIndex(int side, int node) {
    if (side < 4 && node == 0) return side;
    if (side >= 4 && side < 10 && node < 2) return kEdges[side-4][node];
    if (side >= 10 && side < 14 && node < 3) return kFaces[side-10][node];
    if (side == 14 && node < 4) return node;
    std::cout << "HierarquicalTetrahedron::SideNodeLocIndex inconsistent side or node " << side
              << ' ' << node << std::endl;
    PanicButton();
    return -1;
}

int HierarquicalTetrahedron::NShapeFunctions(VecInt &orders) {
    int nsf_tot = 0;
    for (int is = 0; is < NSides; is++) nsf_tot += NShapeFunctions(is, orders[is]);
    return nsf_tot;
}

int HierarquicalTetrahedron::NShapeFunctions(int side, int order){
    if (order < 1) PanicButton();
    if (side < 4)  return 1;
    if (side < 10) return Hierarquical::SimplexBubbleCount(1, order);
    if (side < 14) return Hierarquical::SimplexBubbleCount(2, order);
    if (side == 14) return Hierarquical::SimplexBubbleCount(3, order);
    std::cout << "HierarquicalTetrahedron::NShapeFunctions : Wrong side " << side << "\n";
    PanicButton();
    return -1;
}

void HierarquicalTetrahedron::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    VecInt ids(4);
    ids << 0, 1, 2, 3;
    Shape(xi, phi, dphi, orders, ids);
}

void HierarquicalTetrahedron::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids) {
    const int minorder = orders.minCoeff();
    const int maxorder = orders.maxCoeff();
    if (minorder < 0) PanicButton();
    if (minorder == 0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }

    // Barycentric coordinates: corner 0 -> 1-xi-eta-zeta, 1 -> xi, 2 -> eta, 3 -> zeta
    const REAL l[4] = {1. - xi[0] - xi[1] - xi[2], xi[0], xi[1], xi[2]};
    static const REAL dl[4][3] = {{-1.,-1.,-1.},{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}};

    for (int i = 0; i < 4; i++){
        phi[i] = l[i];
        for (int d = 0; d < 3; d++) dphi(d,i) = dl[i][d];
    }
    if (maxorder == 1) return;

    int count = 4;
    VecDouble psi, dpsi, P, dP, d2P, Q, dQ, d2Q, R, dR, d2R;

    // Edges: phi_k = l_lo*l_hi*psi_k(l_hi - l_lo) (same as the triangle edges)
    for (int e = 0; e < 6; e++){
        const int side = 4 + e;
        const int nedge = NShapeFunctions(side, orders[side]);
        if (nedge == 0) continue;
        int a, b;
        Hierarquical::OrientEdge(kEdges[e][0], kEdges[e][1], ids, a, b);
        const REAL blend = l[a]*l[b];
        Hierarquical::EdgeKernels(l[b] - l[a], nedge+1, psi, dpsi);
        for (int k = 2; k <= nedge+1; k++){
            phi[count] = blend*psi[k];
            for (int d = 0; d < 3; d++){
                const REAL dblend = dl[a][d]*l[b] + l[a]*dl[b][d];
                dphi(d,count) = dblend*psi[k] + blend*dpsi[k]*(dl[b][d] - dl[a][d]);
            }
            count++;
        }
    }

    // Faces, p >= 3: with the face corners sorted by global index (a,b,c),
    // phi = la*lb*lc * P_i(lb-la) * P_j(2*lc-1), i+j <= p-3 (same as the triangle interior)
    for (int f = 0; f < 4; f++){
        const int side = 10 + f;
        const int p = orders[side];
        if (p < 3) continue;
        const std::array<int,3> v = Hierarquical::OrientTriangle(kFaces[f][0], kFaces[f][1], kFaces[f][2], ids);
        const int a = v[0], b = v[1], c = v[2];
        const REAL B = l[a]*l[b]*l[c];
        REAL dB[3], du[3], dv[3];
        for (int d = 0; d < 3; d++){
            dB[d] = dl[a][d]*l[b]*l[c] + l[a]*dl[b][d]*l[c] + l[a]*l[b]*dl[c][d];
            du[d] = dl[b][d] - dl[a][d];
            dv[d] = 2.*dl[c][d];
        }
        Hierarquical::Legendre(l[b] - l[a], p-3, P, dP, d2P);
        Hierarquical::Legendre(2.*l[c] - 1., p-3, Q, dQ, d2Q);
        for (int n = 0; n <= p-3; n++){
            for (int i = 0; i <= n; i++){
                const int j = n - i;
                phi[count] = B*P[i]*Q[j];
                for (int d = 0; d < 3; d++){
                    dphi(d,count) = dB[d]*P[i]*Q[j] + B*dP[i]*du[d]*Q[j] + B*P[i]*dQ[j]*dv[d];
                }
                count++;
            }
        }
    }

    // Interior, p >= 4: l0*l1*l2*l3 * P_i(l1-l0) * P_j(2*l2-1) * P_k(2*l3-1), i+j+k <= p-4
    const int p = orders[14];
    if (p >= 4){
        const REAL B = l[0]*l[1]*l[2]*l[3];
        REAL dB[3], du[3], dv[3], dw[3];
        for (int d = 0; d < 3; d++){
            dB[d] = dl[0][d]*l[1]*l[2]*l[3] + l[0]*dl[1][d]*l[2]*l[3]
                  + l[0]*l[1]*dl[2][d]*l[3] + l[0]*l[1]*l[2]*dl[3][d];
            du[d] = dl[1][d] - dl[0][d];
            dv[d] = 2.*dl[2][d];
            dw[d] = 2.*dl[3][d];
        }
        Hierarquical::Legendre(l[1] - l[0], p-4, P, dP, d2P);
        Hierarquical::Legendre(2.*l[2] - 1., p-4, Q, dQ, d2Q);
        Hierarquical::Legendre(2.*l[3] - 1., p-4, R, dR, d2R);
        for (int n = 0; n <= p-4; n++){
            for (int i = 0; i <= n; i++){
                for (int j = 0; j <= n-i; j++){
                    const int k = n - i - j;
                    phi[count] = B*P[i]*Q[j]*R[k];
                    for (int d = 0; d < 3; d++){
                        dphi(d,count) = dB[d]*P[i]*Q[j]*R[k] + B*dP[i]*du[d]*Q[j]*R[k]
                                      + B*P[i]*dQ[j]*dv[d]*R[k] + B*P[i]*Q[j]*dR[k]*dw[d];
                    }
                    count++;
                }
            }
        }
    }
}

void HierarquicalTetrahedron::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    PanicButton();
}
