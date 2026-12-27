#include "ShapeTetrahedronCub.h"

const int ShapeTetrahedronCub::Dimension;
const int ShapeTetrahedronCub::NSides;
const int ShapeTetrahedronCub::NShape;
const int ShapeTetrahedronCub::NCornerNodes;
const int ShapeTetrahedronCub::NEdges;
const int ShapeTetrahedronCub::NFaces;
const int ShapeTetrahedronCub::NVolumes;
const ElementType ShapeTetrahedronCub::ElType;

namespace {
// Nodes in the VTK order (VTK_LAGRANGE_TETRAHEDRON of order 3), given by their reference
// coordinates multiplied by 3 (lattice points of the cubic tetrahedron):
//   vertices 0-3;
//   edges 0-1, 1-2, 2-0, 0-3, 1-3, 2-3, two nodes each, from the first to the second vertex;
//   faces (0,1,3), (1,2,3), (0,2,3), (0,1,2).
// GmshTools permutes the gmsh element type 29 into this order.
const int kNode[20][3] = {
    {0,0,0},{3,0,0},{0,3,0},{0,0,3},     // vertices
    {1,0,0},{2,0,0},                     // edge 0-1
    {2,1,0},{1,2,0},                     // edge 1-2
    {0,2,0},{0,1,0},                     // edge 2-0
    {0,0,1},{0,0,2},                     // edge 0-3
    {2,0,1},{1,0,2},                     // edge 1-3
    {0,2,1},{0,1,2},                     // edge 2-3
    {1,0,1},{1,1,1},{0,1,1},{1,1,0}};    // faces (0,1,3), (1,2,3), (0,2,3), (0,1,2)

// Barycentric lattice index (n0,n1,n2,n3), n0+n1+n2+n3 = 3, of node n
inline void LatticeIndex(int n, int idx[4]){
    idx[1] = kNode[n][0];
    idx[2] = kNode[n][1];
    idx[3] = kNode[n][2];
    idx[0] = 3 - idx[1] - idx[2] - idx[3];
}

// f_n(L) = prod_{m<n} (3L - m)/(m + 1) for n = 0..3, with its first and second derivatives.
// The Lagrange function of the node with lattice index (n0..n3) is prod_k f_{n_k}(L_k)
inline void LatticeFactors(REAL L, REAL f[4], REAL df[4], REAL d2f[4]){
    f[0] = 1.;                                  df[0] = 0.;                      d2f[0] = 0.;
    f[1] = 3.*L;                                df[1] = 3.;                      d2f[1] = 0.;
    f[2] = 1.5*L*(3.*L - 1.);                   df[2] = 9.*L - 1.5;              d2f[2] = 9.;
    f[3] = 0.5*L*(3.*L - 1.)*(3.*L - 2.);       df[3] = 13.5*L*L - 9.*L + 1.;    d2f[3] = 27.*L - 9.;
}

// Barycentric coordinates and their (constant) gradients
inline void Barycentric(const VecDouble &xi, REAL L[4]){
    L[1] = xi[0];
    L[2] = xi[1];
    L[3] = xi[2];
    L[0] = 1. - L[1] - L[2] - L[3];
}
const REAL kGradL[4][3] = {{-1.,-1.,-1.},{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}};
}

void ShapeTetrahedronCub::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    REAL L[4], f[4][4], df[4][4], d2f[4][4];
    Barycentric(xi, L);
    for (int k = 0; k < 4; k++) LatticeFactors(L[k], f[k], df[k], d2f[k]);

    for (int n = 0; n < NShape; n++){
        int idx[4];
        LatticeIndex(n, idx);
        phi[n] = f[0][idx[0]]*f[1][idx[1]]*f[2][idx[2]]*f[3][idx[3]];
        for (int d = 0; d < 3; d++) dphi(d,n) = 0.;
        for (int k = 0; k < 4; k++){
            // dphi/dL_k
            REAL dk = df[k][idx[k]];
            for (int j = 0; j < 4; j++) if (j != k) dk *= f[j][idx[j]];
            for (int d = 0; d < 3; d++) dphi(d,n) += dk*kGradL[k][d];
        }
    }
}

void ShapeTetrahedronCub::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    REAL L[4], f[4][4], df[4][4], d2f[4][4];
    Barycentric(xi, L);
    for (int k = 0; k < 4; k++) LatticeFactors(L[k], f[k], df[k], d2f[k]);

    for (int n = 0; n < NShape; n++){
        int idx[4];
        LatticeIndex(n, idx);
        ddphi[n].setZero();
        for (int k = 0; k < 4; k++){
            for (int l = 0; l < 4; l++){
                // d2phi/(dL_k dL_l)
                REAL dkl = 1.;
                for (int j = 0; j < 4; j++){
                    if (k == l) dkl *= (j == k) ? d2f[j][idx[j]] : f[j][idx[j]];
                    else        dkl *= (j == k || j == l) ? df[j][idx[j]] : f[j][idx[j]];
                }
                for (int a = 0; a < 3; a++)
                    for (int b = 0; b < 3; b++) ddphi[n](a,b) += dkl*kGradL[k][a]*kGradL[l][b];
            }
        }
    }
}

void ShapeTetrahedronCub::getCoordinates(MatrixDouble &coord) {
    for (int n = 0; n < NShape; n++)
        for (int d = 0; d < 3; d++) coord(d,n) = kNode[n][d]/3.;
}
