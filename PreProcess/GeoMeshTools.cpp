#include "GeoMeshTools.h"
#include "GeoElementT.h"
#include "GmshTools.h"
#include "Node.h"
#include "ShapeOneDCub.h"
#include "ShapeOneDLin.h"
#include "ShapeOneDQua.h"
#include "ShapePoint.h"

GeoMesh *GeoMeshTools::CreateUniformLine(double x0, double x1, int nel, int geoOrder, int matVolume, int matStart, int matEnd){
    if (nel < 1 || geoOrder < 1 || geoOrder > 3){
        std::cout << "GeoMeshTools::CreateUniformLine: invalid number of elements or order\n";
        PanicButton();
    }
    GeoMesh *gmesh = new GeoMesh();
    gmesh->SetDimension(1);
    const double h = (x1 - x0) / nel;
    auto addNode = [gmesh](double x){
        VecDouble coord = VecDouble::Zero(3);
        coord[0] = x;
        const int index = static_cast<int>(gmesh->NodeVec().size());
        gmesh->NodeVec().push_back(new Node(coord, index));
        return index;
    };
    for (int i = 0; i <= nel; i++) addNode(x0 + i * h);

    // lines: node order of the shape functions (ends, then the interior nodes from the first end)
    for (int e = 0; e < nel; e++){
        VecInt nodes(geoOrder + 1);
        nodes[0] = e;
        nodes[1] = e + 1;
        for (int k = 1; k < geoOrder; k++) nodes[1 + k] = addNode(x0 + e * h + k * h / geoOrder);
        const int index = static_cast<int>(gmesh->ElementVec().size());
        int mat = matVolume;
        GeoElement *gel = nullptr;
        switch (geoOrder){
            case 1: gel = new GeoElementT<ShapeOneDLin>(index, nodes, gmesh, mat); gel->PrintType() = 3; break;
            case 2: gel = new GeoElementT<ShapeOneDQua>(index, nodes, gmesh, mat); gel->PrintType() = 21; break;
            default: gel = new GeoElementT<ShapeOneDCub>(index, nodes, gmesh, mat); gel->PrintType() = 35; break;
        }
        gmesh->ElementVec().push_back(gel);
    }

    // points at the ends
    for (int side = 0; side < 2; side++){
        int mat = side == 0 ? matStart : matEnd;
        if (mat < 0) continue;
        VecInt nodes(1);
        nodes[0] = side == 0 ? 0 : nel;
        const int index = static_cast<int>(gmesh->ElementVec().size());
        GeoElement *gel = new GeoElementT<ShapePoint>(index, nodes, gmesh, mat);
        gel->PrintType() = 1;
        gmesh->ElementVec().push_back(gel);
    }
    GmshTools::BuildNeighbourInformation(gmesh);
    return gmesh;
}
