#ifndef HIERARQUICAL_TOOLS_H
#define HIERARQUICAL_TOOLS_H

// Building blocks shared by the hierarchical shape functions (HierarquicalOneD, Quad,
// Triangle, Tetrahedron and Hexahedron).
//
// Compatibility between neighbouring elements
// -------------------------------------------
// Edge and face functions are shared by the elements that meet at that edge/face (including
// the lower dimensional boundary elements). Each element must therefore build them from data
// that does not depend on the element: the global (geometric mesh) indices of the corners.
//  - Edges run from the corner with the smaller global index to the one with the larger.
//  - Triangular faces use their corners sorted by global index (a < b < c).
//  - Quadrilateral faces use as origin the corner with the smallest global index; the first
//    axis points to the neighbour (in the face) with the smaller global index and the second
//    axis to the other neighbour.
// With these rules the trace of an element's functions on an edge/face is the same as the
// functions of the element of that edge/face, so the shared DOFs mean the same function.

#include <algorithm>
#include <array>
#include "DataTypes.h"

namespace Hierarquical {

/// Legendre polynomials P_n(x) and their first and second derivatives, n = 0..num
inline void Legendre(REAL x, int num, VecDouble &P, VecDouble &dP, VecDouble &d2P){
    if (num < 0) num = 0;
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

/// 1D bubbles b_k(s) = P_k(s) - P_{k-2}(s) and derivatives, k = 2..p (entries 0 and 1 unused).
/// These are the interior functions of HierarquicalOneD and the edge traces of every element.
inline void Bubbles(REAL s, int p, VecDouble &b, VecDouble &db){
    VecDouble P, dP, d2P;
    Legendre(s, std::max(p,1), P, dP, d2P);
    b.setZero(std::max(p+1,2)); db.setZero(std::max(p+1,2));
    for (int k = 2; k <= p; k++){
        b[k]  = P[k]  - P[k-2];
        db[k] = dP[k] - dP[k-2];
    }
}

/// Edge kernels of simplices: psi_k(s) = -4(2k-1)/(k(k-1)) P'_{k-1}(s), k = 2..p, so that
/// la*lb*psi_k(lb-la) = b_k(lb-la) on the edge (la + lb = 1).
inline void EdgeKernels(REAL s, int p, VecDouble &psi, VecDouble &dpsi){
    VecDouble P, dP, d2P;
    Legendre(s, std::max(p-1,0), P, dP, d2P);
    psi.setZero(std::max(p+1,2)); dpsi.setZero(std::max(p+1,2));
    for (int k = 2; k <= p; k++){
        const REAL c = -4.*(2.*k-1.)/(k*(k-1.));
        psi[k]  = c*dP[k-1];
        dpsi[k] = c*d2P[k-1];
    }
}

/// Local corners of an edge ordered from the smaller to the larger global index
inline void OrientEdge(int a, int b, const VecInt &ids, int &lo, int &hi){
    if (ids[a] < ids[b]) { lo = a; hi = b; }
    else                 { lo = b; hi = a; }
}

/// Local corners of a triangular face sorted by global index
inline std::array<int,3> OrientTriangle(int a, int b, int c, const VecInt &ids){
    std::array<int,3> v = {a, b, c};
    std::sort(v.begin(), v.end(), [&ids](int x, int y){ return ids[x] < ids[y]; });
    return v;
}

/// Quadrilateral face given by its local corners in cyclic order: returns {origin, s-end, t-end}
inline std::array<int,3> OrientQuad(const std::array<int,4> &v, const VecInt &ids){
    int m = 0;
    for (int i = 1; i < 4; i++) if (ids[v[i]] < ids[v[m]]) m = i;
    const int n1 = v[(m+1)%4], n2 = v[(m+3)%4];
    if (ids[n1] < ids[n2]) return {v[m], n1, n2};
    return {v[m], n2, n1};
}

/// Number of interior functions of a simplex of dimension dim and order p
inline int SimplexBubbleCount(int dim, int p){
    if (dim == 1) return std::max(p-1,0);
    if (dim == 2) return p >= 3 ? (p-1)*(p-2)/2 : 0;
    return p >= 4 ? (p-1)*(p-2)*(p-3)/6 : 0;
}

} // namespace Hierarquical

#endif
