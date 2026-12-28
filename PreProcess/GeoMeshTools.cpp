#include "GeoMeshTools.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <tuple>
#include "GeoElementT.h"
#include "GmshTools.h"
#include "Node.h"
#include "ShapeHexahedron.h"
#include "ShapeHexahedronQua.h"
#include "ShapeOneDCub.h"
#include "ShapeOneDLin.h"
#include "ShapeOneDQua.h"
#include "ShapePoint.h"
#include "ShapeQuadrilateralLin.h"
#include "ShapeQuadrilateralQua.h"
#include "ShapeTetrahedronCub.h"
#include "ShapeTetrahedronLin.h"
#include "ShapeTetrahedronQua.h"
#include "ShapeTriangleCub.h"
#include "ShapeTriangleLin.h"
#include "ShapeTriangleQua.h"

namespace {

int AddNode(GeoMesh *gmesh, double x, double y, double z){
    VecDouble coord = VecDouble::Zero(3);
    coord[0] = x;
    coord[1] = y;
    coord[2] = z;
    const int index = static_cast<int>(gmesh->NodeVec().size());
    gmesh->NodeVec().push_back(new Node(coord, index));
    return index;
}

/// New geometric element of a given print type (gmsh numbering)
GeoElement *NewElement(int printType, int index, VecInt &nodes, GeoMesh *gmesh, int mat){
    GeoElement *gel = nullptr;
    switch (printType){
        case 1:  gel = new GeoElementT<ShapePoint>(index, nodes, gmesh, mat); break;
        case 3:  gel = new GeoElementT<ShapeOneDLin>(index, nodes, gmesh, mat); break;
        case 21: gel = new GeoElementT<ShapeOneDQua>(index, nodes, gmesh, mat); break;
        case 35: gel = new GeoElementT<ShapeOneDCub>(index, nodes, gmesh, mat); break;
        case 5:  gel = new GeoElementT<ShapeTriangleLin>(index, nodes, gmesh, mat); break;
        case 22: gel = new GeoElementT<ShapeTriangleQua>(index, nodes, gmesh, mat); break;
        case 69: gel = new GeoElementT<ShapeTriangleCub>(index, nodes, gmesh, mat); break;
        case 9:  gel = new GeoElementT<ShapeQuadrilateralLin>(index, nodes, gmesh, mat); break;
        case 28: gel = new GeoElementT<ShapeQuadrilateralQua>(index, nodes, gmesh, mat); break;
        case 10: gel = new GeoElementT<ShapeTetrahedronLin>(index, nodes, gmesh, mat); break;
        case 24: gel = new GeoElementT<ShapeTetrahedronQua>(index, nodes, gmesh, mat); break;
        case 71: gel = new GeoElementT<ShapeTetrahedronCub>(index, nodes, gmesh, mat); break;
        case 12: gel = new GeoElementT<ShapeHexahedron>(index, nodes, gmesh, mat); break;
        case 29: gel = new GeoElementT<ShapeHexahedronQua>(index, nodes, gmesh, mat); break;
        default:
            std::cout << "GeoMeshTools: element type " << printType << " not supported\n";
            PanicButton();
    }
    gel->PrintType() = printType;
    return gel;
}

void AddElement(GeoMesh *gmesh, int printType, const std::vector<int> &nodeList, int mat){
    VecInt nodes(nodeList.size());
    for (size_t i = 0; i < nodeList.size(); i++) nodes[i] = nodeList[i];
    const int index = static_cast<int>(gmesh->ElementVec().size());
    gmesh->ElementVec().push_back(NewElement(printType, index, nodes, gmesh, mat));
}

/// Signed volume of the tetrahedron (a, b, c, d)
double TetVolume(GeoMesh *gmesh, const std::vector<int> &t){
    Eigen::Vector3d p[4];
    for (int i = 0; i < 4; i++){
        const VecDouble &x = gmesh->NodeVec()[t[i]]->getCoordinates();
        p[i] = Eigen::Vector3d(x[0], x[1], x[2]);
    }
    return (p[1] - p[0]).cross(p[2] - p[0]).dot(p[3] - p[0]) / 6.;
}

/// Corner lists (local indices) of the facets of a linear element type
const std::vector<std::vector<int>> &Facets(int printType){
    static const std::vector<std::vector<int>> tri = {{0,1},{1,2},{2,0}};
    static const std::vector<std::vector<int>> quad = {{0,1},{1,2},{2,3},{3,0}};
    static const std::vector<std::vector<int>> tet = {{0,2,1},{0,1,3},{1,2,3},{0,3,2}};
    static const std::vector<std::vector<int>> hex = {{0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    switch (printType){
        case 5: return tri;
        case 9: return quad;
        case 10: return tet;
        default: return hex;
    }
}

/// Boundary elements: the facets of the volume elements that belong to a single element
void AddBoundaryElements(GeoMesh *gmesh, int matBoundary){
    if (matBoundary < 0) return;
    std::map<std::vector<int>, std::pair<int,std::vector<int>>> faces;
    const size_t nvol = gmesh->ElementVec().size();
    for (size_t iel = 0; iel < nvol; iel++){
        GeoElement *gel = gmesh->ElementVec()[iel];
        for (const auto &f : Facets(gel->PrintType())){
            std::vector<int> nodes;
            for (int i : f) nodes.push_back(gel->getGeometricNodes()[i]);
            std::vector<int> key = nodes;
            std::sort(key.begin(), key.end());
            auto it = faces.find(key);
            if (it == faces.end()) faces[key] = {1, nodes};
            else it->second.first++;
        }
    }
    for (auto &[key, val] : faces){
        if (val.first != 1) continue;
        const int type = val.second.size() == 2 ? 3 : (val.second.size() == 3 ? 5 : 9);
        AddElement(gmesh, type, val.second, matBoundary);
    }
}

} // namespace

GeoMesh *GeoMeshTools::CreateUniformLine(double x0, double x1, int nel, int geoOrder, int matVolume, int matStart, int matEnd){
    if (nel < 1 || geoOrder < 1 || geoOrder > 3){
        std::cout << "GeoMeshTools::CreateUniformLine: invalid number of elements or order\n";
        PanicButton();
    }
    GeoMesh *gmesh = new GeoMesh();
    gmesh->SetDimension(1);
    const double h = (x1 - x0) / nel;
    for (int i = 0; i <= nel; i++) AddNode(gmesh, x0 + i * h, 0., 0.);

    // lines: node order of the shape functions (ends, then the interior nodes from the first end)
    for (int e = 0; e < nel; e++){
        std::vector<int> nodes = {e, e + 1};
        for (int k = 1; k < geoOrder; k++) nodes.push_back(AddNode(gmesh, x0 + e * h + k * h / geoOrder, 0., 0.));
        AddElement(gmesh, geoOrder == 1 ? 3 : (geoOrder == 2 ? 21 : 35), nodes, matVolume);
    }

    // points at the ends
    if (matStart >= 0) AddElement(gmesh, 1, {0}, matStart);
    if (matEnd >= 0) AddElement(gmesh, 1, {nel}, matEnd);
    GmshTools::BuildNeighbourInformation(gmesh);
    return gmesh;
}

GeoMesh *GeoMeshTools::CreateUniformRectangle(double x0, double y0, double x1, double y1, int nx, int ny, bool triangles,
                                              int matVolume, int matBoundary){
    GeoMesh *gmesh = new GeoMesh();
    gmesh->SetDimension(2);
    for (int j = 0; j <= ny; j++){
        for (int i = 0; i <= nx; i++) AddNode(gmesh, x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny, 0.);
    }
    auto id = [nx](int i, int j){ return j * (nx + 1) + i; };
    for (int j = 0; j < ny; j++){
        for (int i = 0; i < nx; i++){
            const int a = id(i,j), b = id(i+1,j), c = id(i+1,j+1), d = id(i,j+1);
            if (triangles){
                AddElement(gmesh, 5, {a, b, c}, matVolume);
                AddElement(gmesh, 5, {a, c, d}, matVolume);
            } else {
                AddElement(gmesh, 9, {a, b, c, d}, matVolume);
            }
        }
    }
    AddBoundaryElements(gmesh, matBoundary);
    GmshTools::BuildNeighbourInformation(gmesh);
    return gmesh;
}

GeoMesh *GeoMeshTools::CreateUniformBox(const double lo[3], const double hi[3], const int n[3], bool tetrahedra,
                                        int matVolume, int matBoundary){
    GeoMesh *gmesh = new GeoMesh();
    gmesh->SetDimension(3);
    for (int k = 0; k <= n[2]; k++){
        for (int j = 0; j <= n[1]; j++){
            for (int i = 0; i <= n[0]; i++){
                AddNode(gmesh, lo[0] + (hi[0] - lo[0]) * i / n[0], lo[1] + (hi[1] - lo[1]) * j / n[1],
                        lo[2] + (hi[2] - lo[2]) * k / n[2]);
            }
        }
    }
    auto id = [n](int i, int j, int k){ return (k * (n[1] + 1) + j) * (n[0] + 1) + i; };
    // Kuhn subdivision: a tetrahedron per order of the axes, along the path from the lowest to the
    // highest corner of the cell
    const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (int k = 0; k < n[2]; k++){
        for (int j = 0; j < n[1]; j++){
            for (int i = 0; i < n[0]; i++){
                if (!tetrahedra){
                    AddElement(gmesh, 12, {id(i,j,k), id(i+1,j,k), id(i+1,j+1,k), id(i,j+1,k),
                                           id(i,j,k+1), id(i+1,j,k+1), id(i+1,j+1,k+1), id(i,j+1,k+1)}, matVolume);
                    continue;
                }
                for (const auto &p : perms){
                    int c[3] = {i, j, k};
                    std::vector<int> t = {id(c[0],c[1],c[2])};
                    for (int s = 0; s < 3; s++){
                        c[p[s]]++;
                        t.push_back(id(c[0],c[1],c[2]));
                    }
                    if (TetVolume(gmesh, t) < 0.) std::swap(t[1], t[2]);
                    AddElement(gmesh, 10, t, matVolume);
                }
            }
        }
    }
    AddBoundaryElements(gmesh, matBoundary);
    GmshTools::BuildNeighbourInformation(gmesh);
    return gmesh;
}

GeoMesh *GeoMeshTools::ElevateOrder(GeoMesh *linear, int order){
    if (order == 1) return linear;
    // print types of the linear elements and their counterparts of order 2 and 3
    static const std::map<int, std::pair<int,int>> higher = {{1, {1, 1}}, {3, {21, 35}}, {5, {22, 69}}, {9, {28, -1}},
                                                             {10, {24, 71}}, {12, {29, -1}}};
    GeoMesh *gmesh = new GeoMesh();
    gmesh->SetDimension(linear->Dimension());
    // the nodes, shared through their coordinates
    std::map<std::tuple<long long,long long,long long>, int> nodeIds;
    auto node = [&](const VecDouble &x){
        const double scale = 1.e9;
        auto key = std::make_tuple(std::llround(x[0] * scale), std::llround(x[1] * scale), std::llround(x[2] * scale));
        auto it = nodeIds.find(key);
        if (it != nodeIds.end()) return it->second;
        const int index = AddNode(gmesh, x[0], x[1], x[2]);
        nodeIds[key] = index;
        return index;
    };
    for (GeoElement *gel : linear->ElementVec()){
        if (!gel) continue;
        auto it = higher.find(gel->PrintType());
        if (it == higher.end()){
            std::cout << "GeoMeshTools::ElevateOrder: the mesh must be linear\n";
            PanicButton();
        }
        const int type = order == 2 ? it->second.first : it->second.second;
        if (type < 0 || order > 3){
            std::cout << "GeoMeshTools::ElevateOrder: order " << order << " not available for element type "
                      << gel->PrintType() << "\n";
            PanicButton();
        }
        if (type == 1){
            AddElement(gmesh, 1, {node(linear->NodeVec()[gel->getGeometricNodes()[0]]->getCoordinates())}, gel->Material());
            continue;
        }
        // the reference coordinates of the nodes of the new element, mapped by the linear element
        static const std::map<int,int> nnodes = {{21, 3}, {35, 4}, {22, 6}, {69, 10}, {28, 9}, {24, 10}, {71, 20}, {29, 27}};
        VecInt dummy(nnodes.at(type));
        dummy.setConstant(gel->getGeometricNodes()[0]);
        int mat = gel->Material();
        GeoElement *ref = NewElement(type, 0, dummy, linear, mat);
        std::vector<int> nodes;
        for (int i = 0; i < ref->NGeometricNodes(); i++){
            VecDouble xi = ref->NodeCoord(i).head(gel->Dimension());
            VecDouble x(3);
            gel->ComputeX(xi, x);
            nodes.push_back(node(x));
        }
        delete ref;
        AddElement(gmesh, type, nodes, gel->Material());
    }
    GmshTools::BuildNeighbourInformation(gmesh);
    return gmesh;
}
