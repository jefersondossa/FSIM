#ifndef HIERARQUICAL_EDGE_ORIENTATION_H
#define HIERARQUICAL_EDGE_ORIENTATION_H

#include <type_traits>
#include "DataTypes.h"

/// True for shape classes that declare `static constexpr bool HierarquicEdges = true;`.
/// Those classes build the edge shape functions with the local edge direction,
/// from node SideNodeLocIndex(side,0) to node SideNodeLocIndex(side,1).
template<class shape, class = void>
struct HasHierarquicEdges : std::false_type {};

template<class shape>
struct HasHierarquicEdges<shape, std::void_t<decltype(shape::HierarquicEdges)>>
    : std::bool_constant<shape::HierarquicEdges> {};

/// Makes the edge shape functions of neighbouring elements compatible.
///
/// An edge is shared by elements that may run over it in opposite directions. The global
/// direction of an edge goes from its smaller to its larger geometric node index. The k-th
/// function of an edge (polynomial degree k+2) is built in the local direction; reversing the
/// edge parameter multiplies it by (-1)^(k+2), so the odd-degree functions change sign when
/// the local and global directions differ.
///
/// @param geoNodes global (geometric mesh) indices of the element nodes; the corners come first
/// @param orders   order of each side, the same vector given to shape::Shape
template<class shape>
void OrientHierarquicEdges(const VecInt &geoNodes, const VecInt &orders, VecDouble &phi, MatrixDouble &dphi){
    if (orders.minCoeff() < 1) return; // order 0: a single constant function

    int count = 0;
    for (int side = 0; side < shape::NSides; side++){
        const int nshape = shape::NShapeFunctions(side, orders[side]);
        if (shape::NSideNodes(side) == 2){
            const int a = geoNodes[shape::SideNodeLocIndex(side,0)];
            const int b = geoNodes[shape::SideNodeLocIndex(side,1)];
            if (a > b){
                for (int k = 1; k < nshape; k += 2){ // degrees 3, 5, 7, ...
                    phi[count+k] = -phi[count+k];
                    dphi.col(count+k) *= -1.;
                }
            }
        }
        count += nshape;
    }
}

#endif
