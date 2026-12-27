#include "ShapeHexahedronQua.h"

const int ShapeHexahedronQua::Dimension;
const int ShapeHexahedronQua::NSides;
const int ShapeHexahedronQua::NShape;
const int ShapeHexahedronQua::NCornerNodes;
const int ShapeHexahedronQua::NEdges;
const int ShapeHexahedronQua::NFaces;
const int ShapeHexahedronQua::NVolumes;
const ElementType ShapeHexahedronQua::ElType;

namespace {
// Reference coordinates of the nodes, in the VTK ordering of the 27-node hexahedron
const int kNode[27][3] = {
    {-1,-1,-1},{ 1,-1,-1},{ 1, 1,-1},{-1, 1,-1},{-1,-1, 1},{ 1,-1, 1},{ 1, 1, 1},{-1, 1, 1}, // corners
    { 0,-1,-1},{ 1, 0,-1},{ 0, 1,-1},{-1, 0,-1},                                             // edges z=-1
    { 0,-1, 1},{ 1, 0, 1},{ 0, 1, 1},{-1, 0, 1},                                             // edges z=+1
    {-1,-1, 0},{ 1,-1, 0},{ 1, 1, 0},{-1, 1, 0},                                             // vertical edges
    {-1, 0, 0},{ 1, 0, 0},{ 0,-1, 0},{ 0, 1, 0},{ 0, 0,-1},{ 0, 0, 1},                       // faces
    { 0, 0, 0}};                                                                             // centre

// 1D quadratic Lagrange functions on the nodes -1, 0, 1 and their derivatives
inline void Lagrange1D(REAL x, REAL L[3], REAL dL[3]){
    L[0] = 0.5*x*(x - 1.);  dL[0] = x - 0.5;   // node -1
    L[1] = 1. - x*x;        dL[1] = -2.*x;     // node  0
    L[2] = 0.5*x*(x + 1.);  dL[2] = x + 0.5;   // node  1
}
}

void ShapeHexahedronQua::Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders) {
    REAL L[3][3], dL[3][3];
    for (int d = 0; d < 3; d++) Lagrange1D(xi[d], L[d], dL[d]);

    for (int n = 0; n < NShape; n++){
        const int i = kNode[n][0] + 1, j = kNode[n][1] + 1, k = kNode[n][2] + 1;
        phi[n] = L[0][i]*L[1][j]*L[2][k];
        dphi(0,n) = dL[0][i]*L[1][j]*L[2][k];
        dphi(1,n) = L[0][i]*dL[1][j]*L[2][k];
        dphi(2,n) = L[0][i]*L[1][j]*dL[2][k];
    }
}

void ShapeHexahedronQua::ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi) {
    REAL L[3][3], dL[3][3], d2L[3][3];
    for (int d = 0; d < 3; d++){
        Lagrange1D(xi[d], L[d], dL[d]);
        d2L[d][0] = 1.; d2L[d][1] = -2.; d2L[d][2] = 1.;
    }
    for (int n = 0; n < NShape; n++){
        const int idx[3] = {kNode[n][0] + 1, kNode[n][1] + 1, kNode[n][2] + 1};
        for (int a = 0; a < 3; a++){
            for (int b = 0; b < 3; b++){
                REAL v = 1.;
                for (int d = 0; d < 3; d++){
                    if (d == a && d == b) v *= d2L[d][idx[d]];
                    else if (d == a || d == b) v *= dL[d][idx[d]];
                    else v *= L[d][idx[d]];
                }
                ddphi[n](a,b) = v;
            }
        }
    }
}

void ShapeHexahedronQua::getCoordinates(MatrixDouble &coord) {
    for (int n = 0; n < NShape; n++){
        for (int d = 0; d < 3; d++) coord(d,n) = kNode[n][d];
    }
}
