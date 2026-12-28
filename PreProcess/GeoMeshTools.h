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

}


#endif
