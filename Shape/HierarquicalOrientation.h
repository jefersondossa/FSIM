#ifndef HIERARQUICAL_ORIENTATION_H
#define HIERARQUICAL_ORIENTATION_H

#include <type_traits>
#include "DataTypes.h"

/// True for shape classes that declare `static constexpr bool UsesGlobalNodeIds = true;`.
/// Those classes provide
///   static void Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids);
/// where ids are the global indices of the element corners, used to orient the edge and face
/// functions so that neighbouring elements share the same functions (see HierarquicalTools.h).
template<class shape, class = void>
struct HasGlobalOrientation : std::false_type {};

template<class shape>
struct HasGlobalOrientation<shape, std::void_t<decltype(shape::UsesGlobalNodeIds)>>
    : std::bool_constant<shape::UsesGlobalNodeIds> {};

#endif
