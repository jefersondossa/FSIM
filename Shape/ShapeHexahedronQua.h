#ifndef SHAPEHEXAHEDRONQUA
#define SHAPEHEXAHEDRONQUA

#include "DataTypes.h"
#include "IntRuleHexahedron.h"
/// Quadratic (27-node, triquadratic) hexahedron with the node ordering of VTK (VTK_TRIQUADRATIC_HEXAHEDRON,
/// cell type 29); GmshTools permutes the gmsh element type 12 into this order:
/// 8 corners, 12 edge mid-nodes, 6 face centres and the element centre.
class ShapeHexahedronQua{
public:
    // Type definition of local integration rule
    typedef IntRuleHexahedron LocIntRule;

    // Element dimension
    const static int Dimension = 3;

    // Element number of sides - For Lagrangian elements, this is the same as the number of nodes
    const static int NSides = 27;

    // Number of element nodes
    const static int NShape = 27;

    // Number of corner (vertex) nodes
    const static int NCornerNodes = 8;
    const static int NEdges = 12;
    const static int NFaces = 6;
    const static int NVolumes = 1;

    const static ElementType ElType = ElementType::EHexahedron;

    static int NShapeFunctions(int side, int order){return 1;};
    static int NShapeFunctions(int order){return NShape;};

    /// Shapes the shape function value
    /// @param VecDouble Parametric coordinates 
    /// @param VecDouble Shape function values
    /// @param MatrixDouble Shape function gradient values
    static void Shape(VecDouble &xi, VecDouble &phi, MatrixDouble &dphi, VecInt orders);

    /// Shapes the values of the shape funtion second derivatives    
    /// @param VecDouble Parametric coordinates 
    /// @param std::vector<MatrixDouble> Shape function second derivatives values
    static void ShapeHessian(VecDouble &xi, std::vector<MatrixDouble > &ddphi);

    /// Gets the element nodal coordinates
    /// @param VecDouble Parametric coordinates 
    static void getCoordinates(MatrixDouble &coord);

    // Number of nodes associated with a side
    static int NSideNodes(int side){return 1;};

    static int SideNodeLocIndex(int side, int node){
        return node;
    };
};

#endif
