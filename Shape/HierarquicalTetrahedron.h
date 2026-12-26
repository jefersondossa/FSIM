#ifndef HierarquicalTetrahedron_H
#define HierarquicalTetrahedron_H

#include "DataTypes.h"
#include "IntRuleTetrahedron.h"

/// Hierarchical shape functions of any order on a linear tetrahedron.
/// Sides: corners, edges, faces and the interior. The edge and face functions are oriented
/// with the global indices of the corners (see HierarquicalTools.h), so they match the
/// functions of the neighbouring elements and of the boundary (face) elements.
class HierarquicalTetrahedron{
public:
    // Type definition of local integration rule
    typedef IntRuleTetrahedron LocIntRule;

    // Element dimension
    const static int Dimension = 3;

    // Number of corner (vertex) nodes
    const static int NCornerNodes = 4;
    const static int NEdges = 6;
    const static int NFaces = 4;
    const static int NVolumes = 1;

    const static int NSides = 15;

    const static ElementType ElType = ElementType::ETetrahedron;

    // Edge and face functions are oriented with the global indices of the corners
    static constexpr bool UsesGlobalNodeIds = true;

    // Number of nodes associated with a side
    static int NSideNodes(int side);
    
    // Local node index of a node associated with a side
    static int SideNodeLocIndex(int side, int node);

    // Returns the number of shape functions associated with a side
    static int NShapeFunctions(int side, int order);
    static int NShapeFunctions(int order){return (order+1)*(order+2)*(order+3)/6;};
    
    // Returns the total number of shape functions
    static int NShapeFunctions(VecInt &orders);

    /// Shape function values and derivatives with the local numbering of the corners
    static void Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders);
    /// Same, with the global indices of the corners (size NCornerNodes) orienting edges and faces
    static void Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders, const VecInt &ids);
    
    static void ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi);  
};

#endif
