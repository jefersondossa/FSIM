#include "HierarquicalHexahedron.h"
#include "HierarquicalTools.h"

const int HierarquicalHexahedron::Dimension;
const int HierarquicalHexahedron::NCornerNodes;
const int HierarquicalHexahedron::NEdges;
const int HierarquicalHexahedron::NFaces;
const int HierarquicalHexahedron::NVolumes;
const int HierarquicalHexahedron::NSides;
const ElementType HierarquicalHexahedron::ElType;

namespace {
// Sides: 0-7 corners, 8-19 edges, 20-25 faces (corners in cyclic order), 26 interior
const REAL kCorner[8][3] = {{-1.,-1.,-1.},{1.,-1.,-1.},{1.,1.,-1.},{-1.,1.,-1.},
                            {-1.,-1., 1.},{1.,-1., 1.},{1.,1., 1.},{-1.,1., 1.}};
const int kEdges[12][2] = {{0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7}};
const int kFaces[6][4]  = {{0,1,2,3},{0,1,5,4},{1,2,6,5},{3,2,6,7},{0,3,7,4},{4,5,6,7}};
}

int HierarquicalHexahedron::NSideNodes(int side) {
    if (side < 0 || side >= NSides) PanicButton();
    if (side < 8)  return 1;
    if (side < 20) return 2;
    if (side < 26) return 4;
    return 8;
}

int HierarquicalHexahedron::SideNodeLocIndex(int side, int node) {
    if (side < 8 && node == 0) return side;
    if (side >= 8 && side < 20 && node < 2) return kEdges[side-8][node];
    if (side >= 20 && side < 26 && node < 4) return kFaces[side-20][node];
    if (side == 26 && node < 8) return node;
    std::cout << "HierarquicalHexahedron::SideNodeLocIndex inconsistent side or node " << side
              << ' ' << node << std::endl;
    PanicButton();
    return -1;
}

int HierarquicalHexahedron::NShapeFunctions(VecInt &orders) {
    int nsf_tot = 0;
    for (int is = 0; is < NSides; is++) nsf_tot += NShapeFunctions(is, orders[is]);
    return nsf_tot;
}

int HierarquicalHexahedron::NShapeFunctions(int side, int order){
    if (order < 1) PanicButton();
    if (side < 8)   return 1;
    if (side < 20)  return order-1;
    if (side < 26)  return (order-1)*(order-1);
    if (side == 26) return (order-1)*(order-1)*(order-1);
    std::cout << "HierarquicalHexahedron::NShapeFunctions : Wrong side " << side << "\n";
    PanicButton();
    return -1;
}

void HierarquicalHexahedron::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    VecInt ids(8);
    ids << 0, 1, 2, 3, 4, 5, 6, 7;
    Shape(xi, phi, dphi, orders, ids);
}

void HierarquicalHexahedron::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids) {
    const int minorder = orders.minCoeff();
    const int maxorder = orders.maxCoeff();
    if (minorder < 0) PanicButton();
    if (minorder == 0) {
        phi[0] = 1.0;
        dphi.setZero();
        return;
    }

    // Linear factor (1 + c x)/2, equal to one where the coordinate x equals c = +-1
    auto lin  = [&xi](int d, REAL c){ return 0.5*(1. + c*xi[d]); };

    // Corners: trilinear functions
    for (int i = 0; i < 8; i++){
        const REAL L[3] = {lin(0,kCorner[i][0]), lin(1,kCorner[i][1]), lin(2,kCorner[i][2])};
        phi[i] = L[0]*L[1]*L[2];
        dphi(0,i) = 0.5*kCorner[i][0]*L[1]*L[2];
        dphi(1,i) = 0.5*kCorner[i][1]*L[0]*L[2];
        dphi(2,i) = 0.5*kCorner[i][2]*L[0]*L[1];
    }
    if (maxorder == 1) return;

    int count = 8;
    VecDouble b, db, bt, dbt, bu, dbu;

    // Edges: b_k(s) times the linear factors that are one on the edge,
    // s running from the corner with the smaller global index
    for (int e = 0; e < 12; e++){
        const int side = 8 + e;
        const int nedge = NShapeFunctions(side, orders[side]);
        if (nedge == 0) continue;
        int lo, hi;
        Hierarquical::OrientEdge(kEdges[e][0], kEdges[e][1], ids, lo, hi);
        int d = 0;
        while (kCorner[lo][d] == kCorner[hi][d]) d++;          // edge direction
        const int o1 = (d+1)%3, o2 = (d+2)%3;                   // other directions
        const REAL s = kCorner[hi][d]*xi[d];
        const REAL L1 = lin(o1,kCorner[lo][o1]), L2 = lin(o2,kCorner[lo][o2]);
        Hierarquical::Bubbles(s, nedge+1, b, db);
        for (int k = 2; k <= nedge+1; k++){
            phi[count] = b[k]*L1*L2;
            dphi(d,count)  = db[k]*kCorner[hi][d]*L1*L2;
            dphi(o1,count) = b[k]*0.5*kCorner[lo][o1]*L2;
            dphi(o2,count) = b[k]*L1*0.5*kCorner[lo][o2];
            count++;
        }
    }

    // Faces: b_i(s) b_j(t) times the linear factor that is one on the face,
    // with the face axes of OrientQuad (origin at the corner with the smallest global index)
    for (int f = 0; f < 6; f++){
        const int side = 20 + f;
        const int p = orders[side];
        if (p < 2) continue;
        const std::array<int,3> v = Hierarquical::OrientQuad({kFaces[f][0],kFaces[f][1],kFaces[f][2],kFaces[f][3]}, ids);
        REAL gs[3], gt[3];
        int n = -1; // normal direction: the coordinate shared by the four corners
        for (int d = 0; d < 3; d++){
            gs[d] = 0.5*(kCorner[v[1]][d] - kCorner[v[0]][d]);
            gt[d] = 0.5*(kCorner[v[2]][d] - kCorner[v[0]][d]);
            if (kCorner[kFaces[f][0]][d] == kCorner[kFaces[f][1]][d] &&
                kCorner[kFaces[f][0]][d] == kCorner[kFaces[f][2]][d]) n = d;
        }
        const REAL cn = kCorner[kFaces[f][0]][n];
        const REAL s = gs[0]*xi[0] + gs[1]*xi[1] + gs[2]*xi[2];
        const REAL t = gt[0]*xi[0] + gt[1]*xi[1] + gt[2]*xi[2];
        const REAL Ln = lin(n,cn);
        Hierarquical::Bubbles(s, p, b, db);
        Hierarquical::Bubbles(t, p, bt, dbt);
        for (int i = 2; i <= p; i++){
            for (int j = 2; j <= p; j++){
                phi[count] = b[i]*bt[j]*Ln;
                for (int d = 0; d < 3; d++){
                    dphi(d,count) = (db[i]*gs[d]*bt[j] + b[i]*dbt[j]*gt[d])*Ln;
                }
                dphi(n,count) += b[i]*bt[j]*0.5*cn;
                count++;
            }
        }
    }

    // Interior: b_i(xi) b_j(eta) b_k(zeta), i,j,k = 2..p
    const int p = orders[26];
    if (p >= 2){
        Hierarquical::Bubbles(xi[0], p, b, db);
        Hierarquical::Bubbles(xi[1], p, bt, dbt);
        Hierarquical::Bubbles(xi[2], p, bu, dbu);
        for (int i = 2; i <= p; i++){
            for (int j = 2; j <= p; j++){
                for (int k = 2; k <= p; k++){
                    phi[count] = b[i]*bt[j]*bu[k];
                    dphi(0,count) = db[i]*bt[j]*bu[k];
                    dphi(1,count) = b[i]*dbt[j]*bu[k];
                    dphi(2,count) = b[i]*bt[j]*dbu[k];
                    count++;
                }
            }
        }
    }
}

void HierarquicalHexahedron::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    PanicButton();
}
