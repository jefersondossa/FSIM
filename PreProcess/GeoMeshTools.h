#ifndef GEOMESHTOOLS_H
#define GEOMESHTOOLS_H

#include "GeoMesh.h"
class GeoMesh;


namespace GeoMeshTools{

    /// @brief Uniform mesh of the segment (x0, x1) of the x axis with nel line elements of geometric
    /// order geoOrder (1 to 3) and point elements at its ends. The nodes are the element ends
    /// (indices 0 to nel, from x0) followed by the interior nodes of the elements; the elements
    /// are numbered from x0, then the points at x0 and x1.
    /// @param matVolume material id of the lines
    /// @param matStart material id of the point at x0 (negative: no point)
    /// @param matEnd material id of the point at x1 (negative: no point)
    GeoMesh *CreateUniformLine(double x0, double x1, int nel, int geoOrder, int matVolume, int matStart, int matEnd);

    /// @brief Uniform linear mesh of the rectangle [x0,x1] x [y0,y1] (z = 0) with nx x ny cells:
    /// quadrilaterals, or triangles (each cell split by its diagonal from (x0,y0) to (x1,y1)), and
    /// line elements on the whole boundary
    /// @param matBoundary material id of the boundary lines (negative: no boundary elements)
    GeoMesh *CreateUniformRectangle(double x0, double y0, double x1, double y1, int nx, int ny, bool triangles,
                                    int matVolume, int matBoundary);

    /// @brief Uniform linear mesh of the box [x0,x1] x [y0,y1] x [z0,z1] with nx x ny x nz cells:
    /// hexahedra, or tetrahedra (each cell split in 6 by its diagonal from the lowest to the highest
    /// corner, a conforming subdivision), and surface elements (quadrilaterals or triangles) on the
    /// whole boundary
    /// @param matBoundary material id of the boundary faces (negative: no boundary elements)
    GeoMesh *CreateUniformBox(const double lo[3], const double hi[3], const int n[3], bool tetrahedra,
                              int matVolume, int matBoundary);

    /// @brief Mesh of geometric order 2 or 3 with the same elements and materials as a linear mesh
    /// (lines, triangles, quadrilaterals, tetrahedra, hexahedra and points; order 3 only for lines,
    /// triangles and tetrahedra): the new nodes are placed by the linear map of each element (so the
    /// elements keep their straight sides) and shared by the neighbour elements
    GeoMesh *ElevateOrder(GeoMesh *linear, int order);

}


#endif
