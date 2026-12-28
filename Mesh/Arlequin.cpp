#include "Arlequin.h"
#include "ArlequinMultiplier.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <tuple>
#include "CompMesh.h"
#include "Connect.h"
#include "Element.h"
#include "GeoElementT.h"
#include "GeoMesh.h"
#include "GmshTools.h"
#include "IntPointData.h"
#include "IntRule1d.h"
#include "MatrixType.h"
#include "MixedCompMesh.h"
#include "Node.h"
#include "Poisson.h"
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
#include "VTUGenerator.h"

namespace {

using Vec3 = Eigen::Vector3d;
using Cell = Arlequin::Cell;

const REAL kTol = 1.e-10;

Vec3 ToVec3(const VecDouble &x){
    Vec3 v = Vec3::Zero();
    for (int k = 0; k < std::min<int>(3, x.size()); k++) v[k] = x[k];
    return v;
}

VecDouble ToVecDouble(const Vec3 &v){
    VecDouble x(3);
    x << v[0], v[1], v[2];
    return x;
}

//------------------------------------------------------------------------------
//---------------------------------ELEMENT DATA---------------------------------
//------------------------------------------------------------------------------

/// Shape functions, spatial derivatives (and second derivatives) of an element at the parametric
/// point xi, in the integration data of the element
void Evaluate(Element *el, const VecDouble &xi, bool secondDerivatives = false){
    IntPointData &data = el->IntegrationData();
    data.fAdimCoord = xi;
    el->Reference()->ComputeJacobian(data);
    data.fNeedsD2Phi = secondDerivatives;
    el->ComputeSpatialDerivatives();
    data.fNeedsD2Phi = false;
}

/// Gradients of the shape functions in the global coordinates (3 x nphi). In 1D the derivatives of
/// the integration data are taken along the unit tangent of the line, whose orientation follows the
/// element nodes; in 2D and 3D they are the derivatives with respect to the global coordinates
void GlobalGradients(Element *el, MatrixDouble &G){
    const IntPointData &data = el->IntegrationData();
    const int nphi = data.fPhi.size();
    const int dim = el->Dimension();
    G.setZero(3, nphi);
    if (dim == 1){
        Vec3 t = data.fAxes0.col(0).head(3);
        t /= t.norm();
        for (int a = 0; a < nphi; a++) G.col(a) = t * data.fDPhiX0(0,a);
    } else {
        G.topRows(dim) = data.fDPhiX0.topRows(dim);
    }
}

/// Number of shape functions of an element
int NShapeFunctions(Element *el){
    int nphi = 0;
    for (Connect *c : el->getConnectivity()) nphi += c->GetNShapeFunctions();
    return nphi;
}

/// Solution coefficients of an element (nstate x nphi), in the order of its shape functions
/// (connect by connect, the functions of a connect in order)
void Coefficients(Element *el, int nstate, MatrixDouble &U){
    int nphi = 0;
    for (Connect *c : el->getConnectivity()) nphi += c->GetNShapeFunctions();
    U.setZero(nstate, nphi);
    int count = 0;
    for (Connect *c : el->getConnectivity()){
        const int nshape = c->GetNShapeFunctions();
        if (nshape == 0) continue;
        U.middleCols(count, nshape) = Eigen::Map<const MatrixDouble>(c->Solution().data(), nstate, nshape);
        count += nshape;
    }
}

/// Global equations of the local DOFs of an element (local DOF nstate*a + k: shape function a,
/// state k; a connect stores its DOFs shape-major: seqnum + ishape*nstate + k)
void GlobalEquations(Element *el, int start, std::vector<int> &eqs){
    eqs.clear();
    for (Connect *c : el->getConnectivity()){
        const int nstate = c->GetNStateVariables();
        const int nshape = c->GetNShapeFunctions();
        if (nstate*nshape == 0) continue;
        const int first = start + c->GetSequenceNumber();
        for (int k = 0; k < nshape*nstate; k++) eqs.push_back(first + k);
    }
}

/// Copy of a geometric element (same type and node order) in another geometric mesh
GeoElement *CopyGeoElement(GeoElement *src, int index, VecInt &nodes, GeoMesh *mesh, int matid){
    GeoElement *gel = nullptr;
    switch (src->PrintType()){
        case 1:  gel = new GeoElementT<ShapePoint>(index, nodes, mesh, matid); break;
        case 3:  gel = new GeoElementT<ShapeOneDLin>(index, nodes, mesh, matid); break;
        case 21: gel = new GeoElementT<ShapeOneDQua>(index, nodes, mesh, matid); break;
        case 35: gel = new GeoElementT<ShapeOneDCub>(index, nodes, mesh, matid); break;
        case 5:  gel = new GeoElementT<ShapeTriangleLin>(index, nodes, mesh, matid); break;
        case 22: gel = new GeoElementT<ShapeTriangleQua>(index, nodes, mesh, matid); break;
        case 69: gel = new GeoElementT<ShapeTriangleCub>(index, nodes, mesh, matid); break;
        case 9:  gel = new GeoElementT<ShapeQuadrilateralLin>(index, nodes, mesh, matid); break;
        case 28: gel = new GeoElementT<ShapeQuadrilateralQua>(index, nodes, mesh, matid); break;
        case 10: gel = new GeoElementT<ShapeTetrahedronLin>(index, nodes, mesh, matid); break;
        case 24: gel = new GeoElementT<ShapeTetrahedronQua>(index, nodes, mesh, matid); break;
        case 71: gel = new GeoElementT<ShapeTetrahedronCub>(index, nodes, mesh, matid); break;
        case 12: gel = new GeoElementT<ShapeHexahedron>(index, nodes, mesh, matid); break;
        case 29: gel = new GeoElementT<ShapeHexahedronQua>(index, nodes, mesh, matid); break;
        default:
            std::cout << "Arlequin: element type " << src->PrintType() << " not supported\n";
            PanicButton();
    }
    gel->PrintType() = src->PrintType();
    return gel;
}

/// Polynomial order of the shape functions of an element (largest connect order)
int ElementOrder(Element *el, int defaultOrder){
    int order = 1;
    for (Connect *c : el->getConnectivity()) order = std::max(order, c->GetOrder());
    return std::max(order, defaultOrder);
}

/// Whether an element is a simplex (line, triangle, tetrahedron)
bool IsSimplex(GeoElement *gel){
    return gel->NCornerNodes() == gel->Dimension() + 1;
}

/// Total polynomial degree of the shape functions of an element of order p (tensor elements: dim p)
int TotalDegree(Element *el, int p){
    return IsSimplex(el->Reference()) ? p : p * el->Dimension();
}

/// Coordinates of the corner nodes of a geometric element
std::vector<Vec3> Corners(GeoElement *gel){
    std::vector<Vec3> c;
    GeoMesh *gmesh = gel->Mesh();
    for (int i = 0; i < gel->NCornerNodes(); i++) c.push_back(ToVec3(gmesh->NodeVec()[gel->getGeometricNodes()[i]]->getCoordinates()));
    return c;
}

/// Corner lists (local indices) of the facets of an element: points of a line, edges of a polygon,
/// faces of a polyhedron (tetrahedra and hexahedra)
const std::vector<std::vector<int>> &ElementFacets(int dim, int ncorners){
    static const std::vector<std::vector<int>> line = {{0},{1}};
    static const std::vector<std::vector<int>> tri = {{0,1},{1,2},{2,0}};
    static const std::vector<std::vector<int>> quad = {{0,1},{1,2},{2,3},{3,0}};
    static const std::vector<std::vector<int>> tet = {{0,2,1},{0,1,3},{1,2,3},{0,3,2}};
    static const std::vector<std::vector<int>> hex = {{0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    if (dim == 1) return line;
    if (dim == 2) return ncorners == 3 ? tri : quad;
    if (ncorners == 4) return tet;
    if (ncorners == 8) return hex;
    std::cout << "Arlequin: element with " << ncorners << " corners not supported in 3D\n";
    PanicButton();
    return hex;
}

//------------------------------------------------------------------------------
//------------------------VERTEX FUNCTIONS AND POLYNOMIAL FITS------------------
//------------------------------------------------------------------------------

/// Reference coordinates of the corners of an element (dim x ncorners)
MatrixDouble ReferenceVertices(GeoElement *gel){
    const int dim = gel->Dimension(), nv = gel->NCornerNodes();
    MatrixDouble V(dim, nv);
    for (int c = 0; c < nv; c++) V.col(c) = gel->NodeCoord(c).head(dim);
    return V;
}

/// Linear (simplices: P1, barycentric) or multilinear (quadrilaterals, hexahedra: Q1) functions of
/// the corners at the parametric point xi, their derivatives (dim x nv) and, optionally, their
/// second derivatives (d2N[c]: dim x dim)
void VertexFunctions(GeoElement *gel, const VecDouble &xi, VecDouble &N, MatrixDouble &dN, std::vector<MatrixDouble> *d2N = nullptr){
    const MatrixDouble V = ReferenceVertices(gel);
    const int dim = V.rows(), nv = V.cols();
    N.resize(nv);
    dN.setZero(dim, nv);
    if (d2N) d2N->assign(nv, MatrixDouble::Zero(dim, dim));
    if (nv == dim + 1){
        MatrixDouble M(dim + 1, dim + 1);
        M.topRows(dim) = V;
        M.row(dim).setOnes();
        const MatrixDouble Minv = M.inverse();
        VecDouble rhs(dim + 1);
        rhs.head(dim) = xi.head(dim);
        rhs[dim] = 1.;
        N = Minv * rhs;
        for (int c = 0; c < nv; c++) for (int k = 0; k < dim; k++) dN(k,c) = Minv(c,k);
        return;
    }
    for (int c = 0; c < nv; c++){
        VecDouble f(dim);
        for (int d = 0; d < dim; d++) f[d] = 0.5 * (1. + V(d,c) * xi[d]);
        N[c] = f.prod();
        for (int k = 0; k < dim; k++){
            REAL v = 0.5 * V(k,c);
            for (int d = 0; d < dim; d++) if (d != k) v *= f[d];
            dN(k,c) = v;
            if (!d2N) continue;
            for (int l = 0; l < dim; l++){
                if (l == k) continue;
                REAL w = 0.25 * V(k,c) * V(l,c);
                for (int d = 0; d < dim; d++) if (d != k && d != l) w *= f[d];
                (*d2N)[c](k,l) = w;
            }
        }
    }
}

/// Map from the parametric to the spatial derivatives of an element at its integration data
/// (computed): pseudo-inverse of dx/dxi (dim x 3)
MatrixDouble ParametricToSpatial(Element *el){
    const int dim = el->Dimension();
    const MatrixDouble J = el->IntegrationData().fAxes0.leftCols(dim);
    return (J.transpose() * J).inverse() * J.transpose();
}

/// Polynomial fit of the shape functions of an element: monomial coefficients in the parametric
/// coordinates, exact for polynomial shape functions of degree <= order (total degree for
/// simplices, degree in each coordinate for quadrilaterals and hexahedra), and the constant map to
/// the spatial derivatives (affine elements)
struct PolyFit {
    int dim = 0;
    std::vector<std::array<int,3>> exps;
    MatrixDouble C;     // nmonomials x nphi
    MatrixDouble A;     // dim x 3
};

PolyFit FitShapeFunctions(Element *el, int order){
    PolyFit fit;
    GeoElement *gel = el->Reference();
    const int dim = el->Dimension();
    const int m = std::max(order, 1);
    const bool simplex = IsSimplex(gel);
    const MatrixDouble V = ReferenceVertices(gel);
    fit.dim = dim;
    // exponents (simplices: total degree <= m; tensor elements: each <= m), which also give the
    // fit points (lattice of the simplex, Chebyshev-Lobatto points of [-1,1]^dim)
    for (int a = 0; a <= m; a++){
        for (int b = 0; b <= (dim > 1 ? m : 0); b++){
            for (int c = 0; c <= (dim > 2 ? m : 0); c++){
                if (simplex && a + b + c > m) continue;
                fit.exps.push_back({a, b, c});
            }
        }
    }
    const int nm = fit.exps.size();
    MatrixDouble Vm(nm, nm), P;
    MatrixDouble J0;
    VecDouble xi(dim);
    for (int i = 0; i < nm; i++){
        const auto &e = fit.exps[i];
        if (simplex){
            xi = V.col(0);
            for (int k = 0; k < dim; k++) xi += (V.col(k+1) - V.col(0)) * (REAL(e[k]) / m);
        } else {
            for (int k = 0; k < dim; k++) xi[k] = -std::cos(M_PI * e[k] / m);
        }
        Evaluate(el, xi);
        const IntPointData &d = el->IntegrationData();
        if (i == 0){
            P.resize(nm, d.fPhi.size());
            J0 = d.fAxes0.leftCols(dim);
        } else if ((d.fAxes0.leftCols(dim) - J0).norm() > 1.e-8 * J0.norm()){
            std::cout << "Arlequin: the derivatives of the stabilization need elements with an affine map\n";
            PanicButton();
        }
        P.row(i) = d.fPhi.transpose();
        for (int k = 0; k < nm; k++){
            REAL v = 1.;
            for (int q = 0; q < dim; q++) v *= std::pow(xi[q], fit.exps[k][q]);
            Vm(i,k) = v;
        }
    }
    fit.C = Vm.partialPivLu().solve(P);
    fit.A = (J0.transpose() * J0).inverse() * J0.transpose();
    return fit;
}

/// Derivative of the monomial xi^e with respect to the coordinates in r (multiplicities)
REAL MonomialDerivative(const std::array<int,3> &e, const int r[3], const VecDouble &xi, int dim){
    REAL v = 1.;
    for (int q = 0; q < dim; q++){
        if (r[q] > e[q]) return 0.;
        for (int s = 0; s < r[q]; s++) v *= (e[q] - s);
        v *= std::pow(xi[q], e[q] - r[q]);
    }
    return v;
}

/// Spatial gradients (3 x nphi), Hessians (9 x nphi, row 3i+j) and gradients of the Laplacian
/// (3 x nphi) of the shape functions at the parametric point xi, from their polynomial fit
void FitDerivatives(const PolyFit &fit, const VecDouble &xi, MatrixDouble &grad, MatrixDouble &hess, MatrixDouble &gradLap){
    const int dim = fit.dim, nm = fit.exps.size(), nphi = fit.C.cols();
    MatrixDouble D1 = MatrixDouble::Zero(dim, nphi), D2 = MatrixDouble::Zero(dim*dim, nphi), D3 = MatrixDouble::Zero(dim*dim*dim, nphi);
    for (int k = 0; k < nm; k++){
        for (int a = 0; a < dim; a++){
            int r[3] = {0, 0, 0};
            r[a]++;
            D1.row(a) += MonomialDerivative(fit.exps[k], r, xi, dim) * fit.C.row(k);
            for (int b = 0; b < dim; b++){
                r[b]++;
                D2.row(a*dim + b) += MonomialDerivative(fit.exps[k], r, xi, dim) * fit.C.row(k);
                for (int c = 0; c < dim; c++){
                    r[c]++;
                    D3.row((a*dim + b)*dim + c) += MonomialDerivative(fit.exps[k], r, xi, dim) * fit.C.row(k);
                    r[c]--;
                }
                r[b]--;
            }
        }
    }
    const MatrixDouble &A = fit.A;
    grad = A.transpose() * D1;
    hess.setZero(9, nphi);
    gradLap.setZero(3, nphi);
    for (int i = 0; i < 3; i++){
        for (int j = 0; j < 3; j++){
            for (int a = 0; a < dim; a++){
                for (int b = 0; b < dim; b++) hess.row(3*i + j) += A(a,i) * A(b,j) * D2.row(a*dim + b);
            }
        }
    }
    for (int k = 0; k < 3; k++){
        for (int i = 0; i < 3; i++){
            for (int a = 0; a < dim; a++){
                for (int b = 0; b < dim; b++){
                    for (int c = 0; c < dim; c++) gradLap.row(k) += A(a,i) * A(b,i) * A(c,k) * D3.row((a*dim + b)*dim + c);
                }
            }
        }
    }
}

//------------------------------------------------------------------------------
//--------------------------------CONVEX POLYTOPES------------------------------
//------------------------------------------------------------------------------

/// Convex polytope: an interval [a, b] of the x axis, a polygon (ordered vertices) or a polyhedron
/// (faces, ordered vertices each)
struct Polytope {
    int dim = 1;
    REAL a = 0., b = 0.;
    std::vector<Vec3> polygon;
    std::vector<std::vector<Vec3>> faces;
};

/// Half-space n . x <= c
struct HalfSpace {
    Vec3 n;
    REAL c;
};

Polytope ElementPolytope(GeoElement *gel){
    Polytope P;
    P.dim = gel->Dimension();
    const std::vector<Vec3> c = Corners(gel);
    if (P.dim == 1){
        P.a = std::min(c[0][0], c[1][0]);
        P.b = std::max(c[0][0], c[1][0]);
    } else if (P.dim == 2){
        P.polygon = c;
    } else {
        for (const auto &f : ElementFacets(3, c.size())){
            std::vector<Vec3> face;
            for (int i : f) face.push_back(c[i]);
            P.faces.push_back(face);
        }
    }
    return P;
}

/// Half-spaces whose intersection is a (convex) element
std::vector<HalfSpace> ElementHalfSpaces(GeoElement *gel){
    const int dim = gel->Dimension();
    const std::vector<Vec3> c = Corners(gel);
    Vec3 g = Vec3::Zero();
    for (const Vec3 &p : c) g += p;
    g /= c.size();
    std::vector<HalfSpace> hs;
    if (dim == 1){
        const REAL a = std::min(c[0][0], c[1][0]), b = std::max(c[0][0], c[1][0]);
        hs.push_back({Vec3(1., 0., 0.), b});
        hs.push_back({Vec3(-1., 0., 0.), -a});
        return hs;
    }
    for (const auto &f : ElementFacets(dim, c.size())){
        Vec3 n, p = Vec3::Zero();
        for (int i : f) p += c[i];
        p /= f.size();
        if (dim == 2){
            const Vec3 e = c[f[1]] - c[f[0]];
            n = Vec3(e[1], -e[0], 0.);
        } else {
            // Newell's normal of the face
            n.setZero();
            for (size_t i = 0; i < f.size(); i++){
                const Vec3 &u = c[f[i]], &v = c[f[(i + 1) % f.size()]];
                n += Vec3((u[1] - v[1]) * (u[2] + v[2]), (u[2] - v[2]) * (u[0] + v[0]), (u[0] - v[0]) * (u[1] + v[1]));
            }
        }
        n.normalize();
        if (n.dot(g - p) > 0.) n = -n;
        hs.push_back({n, n.dot(p)});
    }
    return hs;
}

/// Part of a polygon in the half-space (Sutherland-Hodgman)
std::vector<Vec3> ClipPolygon(const std::vector<Vec3> &P, const HalfSpace &h, REAL tol){
    std::vector<Vec3> out;
    const size_t n = P.size();
    for (size_t i = 0; i < n; i++){
        const Vec3 &cur = P[i], &prev = P[(i + n - 1) % n];
        const REAL sc = h.n.dot(cur) - h.c, sp = h.n.dot(prev) - h.c;
        if (sc <= tol){
            if (sp > tol) out.push_back(prev + (sp / (sp - sc)) * (cur - prev));
            out.push_back(cur);
        } else if (sp <= tol){
            out.push_back(prev + (sp / (sp - sc)) * (cur - prev));
        }
    }
    return out;
}

/// Part of a polytope in the half-space
void Clip(Polytope &P, const HalfSpace &h, REAL tol){
    if (P.dim == 1){
        // h.n = +-x
        if (h.n[0] > 0.) P.b = std::min(P.b, h.c / h.n[0]);
        else P.a = std::max(P.a, h.c / h.n[0]);
        return;
    }
    if (P.dim == 2){
        if (P.polygon.size() >= 3) P.polygon = ClipPolygon(P.polygon, h, tol);
        return;
    }
    // polyhedron: clip the faces and close it with the cap on the plane
    bool outside = false, inside = false;
    for (const auto &f : P.faces){
        for (const Vec3 &v : f){
            const REAL s = h.n.dot(v) - h.c;
            if (s > tol) outside = true;
            if (s < -tol) inside = true;
        }
    }
    if (!outside) return;
    if (!inside){
        P.faces.clear();
        return;
    }
    std::vector<std::vector<Vec3>> faces;
    std::vector<Vec3> cap;
    for (const auto &f : P.faces){
        bool onPlane = true;
        for (const Vec3 &v : f) if (std::fabs(h.n.dot(v) - h.c) > tol) onPlane = false;
        if (onPlane) continue;
        std::vector<Vec3> g = ClipPolygon(f, h, tol);
        if (g.size() < 3) continue;
        for (const Vec3 &v : g) if (std::fabs(h.n.dot(v) - h.c) <= tol) cap.push_back(v);
        faces.push_back(g);
    }
    // unique points of the cap, ordered by their angle around its centroid
    std::vector<Vec3> pts;
    for (const Vec3 &v : cap){
        bool found = false;
        for (const Vec3 &w : pts) if ((v - w).norm() <= 10. * tol) found = true;
        if (!found) pts.push_back(v);
    }
    if (pts.size() >= 3){
        Vec3 g = Vec3::Zero();
        for (const Vec3 &v : pts) g += v;
        g /= pts.size();
        Vec3 u = h.n.unitOrthogonal();
        Vec3 w = h.n.cross(u);
        std::sort(pts.begin(), pts.end(), [&](const Vec3 &p, const Vec3 &q){
            return std::atan2(w.dot(p - g), u.dot(p - g)) < std::atan2(w.dot(q - g), u.dot(q - g));
        });
        faces.push_back(pts);
    }
    P.faces = faces;
}

/// Integration cell of a polytope: a box if it is an axis-aligned box, simplices otherwise
Cell MakeCell(const Polytope &P){
    Cell cell;
    if (P.dim == 1){
        cell.isBox = true;
        cell.lo[0] = P.a;
        cell.hi[0] = P.b;
        cell.measure = std::max(0., P.b - P.a);
        return cell;
    }
    std::vector<Vec3> verts;
    if (P.dim == 2){
        if (P.polygon.size() < 3) return cell;
        for (size_t i = 1; i + 1 < P.polygon.size(); i++){
            const Vec3 &a = P.polygon[0], &b = P.polygon[i], &c = P.polygon[i+1];
            const REAL area = 0.5 * std::fabs((b - a).cross(c - a)[2]);
            if (area <= 0.) continue;
            cell.simplices.push_back({a, b, c, Vec3::Zero()});
            cell.measure += area;
        }
        verts = P.polygon;
    } else {
        Vec3 g = Vec3::Zero();
        int n = 0;
        for (const auto &f : P.faces) for (const Vec3 &v : f){ g += v; n++; verts.push_back(v); }
        if (n == 0) return cell;
        g /= n;
        for (const auto &f : P.faces){
            for (size_t i = 1; i + 1 < f.size(); i++){
                const REAL vol = std::fabs((f[0] - g).cross(f[i] - g).dot(f[i+1] - g)) / 6.;
                if (vol <= 0.) continue;
                cell.simplices.push_back({g, f[0], f[i], f[i+1]});
                cell.measure += vol;
            }
        }
    }
    if (cell.measure <= 0.) return cell;
    // an axis-aligned box: the measure of the polytope is that of its bounding box
    Vec3 lo = verts[0], hi = verts[0];
    for (const Vec3 &v : verts){
        lo = lo.cwiseMin(v);
        hi = hi.cwiseMax(v);
    }
    REAL boxMeasure = 1.;
    for (int d = 0; d < P.dim; d++) boxMeasure *= hi[d] - lo[d];
    if (std::fabs(boxMeasure - cell.measure) <= 1.e-10 * boxMeasure){
        cell.isBox = true;
        cell.lo = lo;
        cell.hi = hi;
    }
    return cell;
}

/// Quadrature rule (spatial points and weights) on a cell: tensor Gauss rule exact for the degree
/// qDir in each coordinate on boxes, collapsed Gauss rule exact for the total degree qTotal on
/// simplices
void CellRule(const Cell &cell, int dim, int qTotal, int qDir, std::vector<Vec3> &pts, std::vector<REAL> &wts){
    pts.clear();
    wts.clear();
    if (cell.measure <= 0.) return;
    if (cell.isBox){
        const int n = qDir / 2 + 1;
        std::vector<VecDouble> s(dim, VecDouble(n)), w(dim, VecDouble(n));
        for (int d = 0; d < dim; d++) IntRule1d::gauleg(cell.lo[d], cell.hi[d], s[d], w[d]);
        const int nz = dim > 2 ? n : 1, ny = dim > 1 ? n : 1;
        for (int k = 0; k < nz; k++){
            for (int j = 0; j < ny; j++){
                for (int i = 0; i < n; i++){
                    Vec3 x = Vec3::Zero();
                    REAL wt = w[0][i];
                    x[0] = s[0][i];
                    if (dim > 1){ x[1] = s[1][j]; wt *= w[1][j]; }
                    if (dim > 2){ x[2] = s[2][k]; wt *= w[2][k]; }
                    pts.push_back(x);
                    wts.push_back(wt);
                }
            }
        }
        return;
    }
    const int n = qTotal / 2 + 2;
    VecDouble s(n), w(n);
    IntRule1d::gauleg(0., 1., s, w);
    for (const auto &S : cell.simplices){
        if (dim == 2){
            const Vec3 e1 = S[1] - S[0], e2 = S[2] - S[0];
            const REAL det = std::fabs(e1.cross(e2)[2]);
            for (int i = 0; i < n; i++){
                for (int j = 0; j < n; j++){
                    const REAL u = s[i], v = s[j] * (1. - s[i]);
                    pts.push_back(S[0] + u * e1 + v * e2);
                    wts.push_back(w[i] * w[j] * (1. - s[i]) * det);
                }
            }
        } else {
            const Vec3 e1 = S[1] - S[0], e2 = S[2] - S[0], e3 = S[3] - S[0];
            const REAL det = std::fabs(e1.cross(e2).dot(e3));
            for (int i = 0; i < n; i++){
                for (int j = 0; j < n; j++){
                    for (int k = 0; k < n; k++){
                        const REAL u = s[i], v = s[j] * (1. - s[i]), t = s[k] * (1. - s[i]) * (1. - s[j]);
                        pts.push_back(S[0] + u * e1 + v * e2 + t * e3);
                        wts.push_back(w[i] * w[j] * w[k] * (1. - s[i]) * (1. - s[i]) * (1. - s[j]) * det);
                    }
                }
            }
        }
    }
}

/// Integration cell of an element
Cell ElementCell(GeoElement *gel){
    return MakeCell(ElementPolytope(gel));
}

/// Size of an element: largest side of its bounding box
REAL ElementSize(GeoElement *gel){
    const std::vector<Vec3> c = Corners(gel);
    Vec3 lo = c[0], hi = c[0];
    for (const Vec3 &v : c){
        lo = lo.cwiseMin(v);
        hi = hi.cwiseMax(v);
    }
    return (hi - lo).maxCoeff();
}

//------------------------------------------------------------------------------
//-----------------------------------DISTANCES----------------------------------
//------------------------------------------------------------------------------

REAL DistancePointSegment(const Vec3 &p, const Vec3 &a, const Vec3 &b){
    const Vec3 ab = b - a;
    const REAL t = std::clamp((p - a).dot(ab) / ab.squaredNorm(), 0., 1.);
    return (p - (a + t * ab)).norm();
}

/// Distance from p to the triangle (a, b, c) (closest point by regions, Ericson)
REAL DistancePointTriangle(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &c){
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const REAL d1 = ab.dot(ap), d2 = ac.dot(ap);
    if (d1 <= 0. && d2 <= 0.) return (p - a).norm();
    const Vec3 bp = p - b;
    const REAL d3 = ab.dot(bp), d4 = ac.dot(bp);
    if (d3 >= 0. && d4 <= d3) return (p - b).norm();
    const REAL vc = d1 * d4 - d3 * d2;
    if (vc <= 0. && d1 >= 0. && d3 <= 0.) return (p - (a + d1 / (d1 - d3) * ab)).norm();
    const Vec3 cp = p - c;
    const REAL d5 = ab.dot(cp), d6 = ac.dot(cp);
    if (d6 >= 0. && d5 <= d6) return (p - c).norm();
    const REAL vb = d5 * d2 - d1 * d6;
    if (vb <= 0. && d2 >= 0. && d6 <= 0.) return (p - (a + d2 / (d2 - d6) * ac)).norm();
    const REAL va = d3 * d6 - d5 * d4;
    if (va <= 0. && (d4 - d3) >= 0. && (d5 - d6) >= 0.)
        return (p - (b + (d4 - d3) / ((d4 - d3) + (d5 - d6)) * (c - b))).norm();
    const REAL denom = 1. / (va + vb + vc);
    return (p - (a + ab * (vb * denom) + ac * (vc * denom))).norm();
}

REAL DistanceToFacet(const Vec3 &p, const std::vector<Vec3> &f){
    switch (f.size()){
        case 1: return (p - f[0]).norm();
        case 2: return DistancePointSegment(p, f[0], f[1]);
        case 3: return DistancePointTriangle(p, f[0], f[1], f[2]);
        default: return std::min(DistancePointTriangle(p, f[0], f[1], f[2]), DistancePointTriangle(p, f[0], f[2], f[3]));
    }
}

} // namespace

//------------------------------------------------------------------------------
//---------------------------------CONSTRUCTION---------------------------------
//------------------------------------------------------------------------------

Arlequin::Arlequin(std::vector<CompMesh *> &meshvec, REAL k0, REAL k1){
    if (meshvec.size() < 2){
        std::cout << "Arlequin: the global and the local meshes are required\n";
        PanicButton();
    }
    fMeshVector = {meshvec[0], meshvec[1], nullptr};
    fK0 = k0;
    fK1 = k1;
}

Arlequin::~Arlequin(){
    // the multiplier meshes are owned by the model (the global and local meshes by the user)
    delete fMeshVector[2];
    delete fMultiplierGeoMesh;
}

void Arlequin::SetUp(){
    // coupled field of each model: the mesh, or the first space of a mixed mesh
    for (int imesh = 0; imesh < 2; imesh++){
        MixedCompMesh *mixed = dynamic_cast<MixedCompMesh *>(fMeshVector[imesh]);
        fPrimal[imesh] = mixed ? mixed->MeshVector()[0] : fMeshVector[imesh];
        if (mixed && mixed->NElements() != fPrimal[imesh]->NElements()){
            std::cout << "Arlequin: the spaces of a mixed mesh must have the elements of the mixed mesh\n";
            PanicButton();
        }
    }
    fDim = fPrimal[0]->Dimension();
    if (fDim < 1 || fDim > 3 || fPrimal[1]->Dimension() != fDim){
        std::cout << "Arlequin: the global and the local meshes must have the same dimension (1, 2 or 3)\n";
        PanicButton();
    }
    if (fPrimal[0]->NState() != fPrimal[1]->NState()){
        std::cout << "Arlequin: the global and the local models must couple the same number of state variables\n";
        PanicButton();
    }
    if (fGlueZoneThickness <= 0.){
        std::cout << "Arlequin: the thickness of the gluing zone must be positive\n";
        PanicButton();
    }

    for (int imesh = 0; imesh < 2; imesh++){
        fBox[imesh].assign(fPrimal[imesh]->NElements(), {Vec3::Zero(), Vec3::Zero()});
        for (int iel : VolumeElements(imesh)){
            GeoElement *gel = fPrimal[imesh]->ElementVec()[iel]->Reference();
            Vec3 lo = Vec3::Constant(1.e300), hi = Vec3::Constant(-1.e300);
            for (int i = 0; i < gel->NGeometricNodes(); i++){
                const Vec3 x = ToVec3(gel->Mesh()->NodeVec()[gel->getGeometricNodes()[i]]->getCoordinates());
                lo = lo.cwiseMin(x);
                hi = hi.cwiseMax(x);
            }
            fBox[imesh][iel] = {lo, hi};
        }
    }

    ComputeGlueBoundary();
    SelectGluingElements();
    ComputeVertexWeights();
    if (fWeightType == ArlequinWeightType::kSmooth) ComputeGluePlanes();
    ComputeIntersections();
    BuildMultiplierMesh();
    SetWeightFunctions();

    std::cout << "ARLEQUIN - gluing zone: " << fGluingElements.size() << " local elements, "
              << fMultiplierSource.size() << " multiplier elements (space of the "
              << (fMultiplierSpace == ArlequinMultiplierSpace::kLocal ? "local" : "global") << " model), "
              << fMeshVector[2]->NGlobalDOF() << " multiplier DOFs, " << NIntersections()
              << " intersections with the global elements" << std::endl;
}

std::vector<int> Arlequin::VolumeElements(int imesh){
    std::vector<int> els;
    CompMesh *cmesh = fPrimal[imesh];
    for (int iel = 0; iel < cmesh->NElements(); iel++){
        Element *el = cmesh->ElementVec()[iel];
        if (el && el->Dimension() == cmesh->Dimension()) els.push_back(iel);
    }
    return els;
}

int Arlequin::NIntersections() const {
    int n = 0;
    for (int iel : fGluingElements) n += static_cast<int>(fLocalPieces[iel].size());
    return n;
}

//------------------------------------------------------------------------------
//------------------------------------GEOMETRY----------------------------------
//------------------------------------------------------------------------------

bool Arlequin::InverseMap(Element *el, const VecDouble &x, VecDouble &xi){
    // Newton iterations on x(xi) = x (least squares on the tangent space)
    GeoElement *gel = el->Reference();
    const int dim = el->Dimension();
    xi = ReferenceVertices(gel).rowwise().mean();
    IntPointData &data = el->IntegrationData();
    const Vec3 xt = ToVec3(x);
    for (int it = 0; it < 50; it++){
        data.fAdimCoord = xi;
        gel->ComputeJacobian(data);
        const MatrixDouble J = data.fAxes0.leftCols(dim);
        const Vec3 r = xt - ToVec3(data.fX);
        const VecDouble dxi = (J.transpose() * J).ldlt().solve(J.transpose() * r);
        xi += dxi;
        if (dxi.norm() < 1.e-14) break;
    }
    VecDouble N;
    MatrixDouble dN;
    VertexFunctions(gel, xi, N, dN);
    return N.minCoeff() >= -1.e-8;
}

void Arlequin::ComputeGlueBoundary(){
    fGlueFacets.clear();
    CompMesh *local = fPrimal[1];
    GeoMesh *gmesh = local->Reference();
    if (!fGlueMatID.empty()){
        // the geometric elements of the given materials
        for (GeoElement *gel : gmesh->ElementVec()){
            if (!gel || fGlueMatID.find(gel->Material()) == fGlueMatID.end()) continue;
            if (gel->Dimension() != fDim - 1){
                std::cout << "Arlequin: the gluing boundary is made of elements of dimension " << fDim - 1 << "\n";
                PanicButton();
            }
            fGlueFacets.push_back(Corners(gel));
        }
    } else {
        // the boundary of the local mesh: facets that belong to a single element
        std::map<std::vector<int>, std::pair<int,std::vector<Vec3>>> facets;
        for (int iel : VolumeElements(1)){
            GeoElement *gel = local->ElementVec()[iel]->Reference();
            const std::vector<Vec3> c = Corners(gel);
            for (const auto &f : ElementFacets(fDim, gel->NCornerNodes())){
                std::vector<int> key;
                std::vector<Vec3> pts;
                for (int i : f){
                    key.push_back(gel->getGeometricNodes()[i]);
                    pts.push_back(c[i]);
                }
                std::sort(key.begin(), key.end());
                auto it = facets.find(key);
                if (it == facets.end()) facets[key] = {1, pts};
                else it->second.first++;
            }
        }
        for (auto &[key, val] : facets){
            if (val.first == 1) fGlueFacets.push_back(val.second);
        }
    }
    if (fGlueFacets.empty()){
        std::cout << "Arlequin: the gluing boundary is empty\n";
        PanicButton();
    }
}

REAL Arlequin::GlueDistance(const VecDouble &x){
    const Vec3 p = ToVec3(x);
    REAL dmin = 1.e300;
    for (const auto &f : fGlueFacets) dmin = std::min(dmin, DistanceToFacet(p, f));
    return dmin;
}

void Arlequin::ComputeGluePlanes(){
    // planes of the gluing facets, normals oriented to the interior of the local model (the
    // centroid of its vertices), without repetitions
    GeoMesh *gmesh = fPrimal[1]->Reference();
    Vec3 centroid = Vec3::Zero(), lo = Vec3::Constant(1.e300), hi = Vec3::Constant(-1.e300);
    int nv = 0;
    for (int iel : VolumeElements(1)){
        for (const Vec3 &x : Corners(fPrimal[1]->ElementVec()[iel]->Reference())){
            centroid += x;
            lo = lo.cwiseMin(x);
            hi = hi.cwiseMax(x);
            nv++;
        }
    }
    centroid /= nv;
    const REAL tol = 1.e-8 * (hi - lo).maxCoeff();
    fGluePlanes.clear();
    for (const auto &f : fGlueFacets){
        Vec3 n = Vec3::Zero();
        if (fDim == 1) n[0] = 1.;
        else if (fDim == 2) n = Vec3(-(f[1] - f[0])[1], (f[1] - f[0])[0], 0.);
        else n = (f[1] - f[0]).cross(f[2] - f[0]);
        n.normalize();
        if (n.dot(centroid - f[0]) < 0.) n = -n;
        const REAL c = n.dot(f[0]);
        bool repeated = false;
        for (const auto &[m, d] : fGluePlanes) if ((m - n).norm() < 1.e-8 && std::fabs(d - c) < tol) repeated = true;
        if (!repeated) fGluePlanes.push_back({n, c});
    }
    // convexity: every vertex of the local model on the inner side of every plane
    for (size_t inode = 0; inode < gmesh->NodeVec().size(); inode++){
        const Vec3 x = ToVec3(gmesh->NodeVec()[inode]->getCoordinates());
        for (const auto &[n, c] : fGluePlanes){
            if (n.dot(x) - c < -tol){
                std::cout << "Arlequin: the smooth weights need a convex local model\n";
                PanicButton();
            }
        }
    }
}

REAL Arlequin::SmoothWeight(const Vec3 &x, Vec3 *grad, Eigen::Matrix3d *hess) const {
    // alpha_1 = (1 - eps) prod_f s(t_f), t_f = (n_f . x - c_f) / L
    const REAL L = fRampLength > 0. ? fRampLength : fGlueZoneThickness;
    const int np = fGluePlanes.size();
    std::vector<REAL> v(np), dv(np), d2v(np);
    for (int f = 0; f < np; f++){
        const REAL t = (fGluePlanes[f].first.dot(x) - fGluePlanes[f].second) / L;
        if (t >= 1.){
            v[f] = 1.; dv[f] = 0.; d2v[f] = 0.;
        } else if (t <= 0.){
            v[f] = 0.; dv[f] = 0.; d2v[f] = 0.;
        } else {
            v[f] = t * t * (3. - 2. * t);
            dv[f] = 6. * t * (1. - t) / L;
            d2v[f] = (6. - 12. * t) / (L * L);
        }
    }
    const REAL scale = 1. - fEpsilon;
    REAL value = scale;
    for (int f = 0; f < np; f++) value *= v[f];
    // products of the factors except f (and g), without divisions
    auto prodExcept = [&](int f, int g){
        REAL p = scale;
        for (int k = 0; k < np; k++) if (k != f && k != g) p *= v[k];
        return p;
    };
    if (grad){
        grad->setZero();
        for (int f = 0; f < np; f++) if (dv[f] != 0.) *grad += prodExcept(f, -1) * dv[f] * fGluePlanes[f].first;
    }
    if (hess){
        hess->setZero();
        for (int f = 0; f < np; f++){
            const Vec3 &nf = fGluePlanes[f].first;
            if (d2v[f] != 0.) *hess += prodExcept(f, -1) * d2v[f] * nf * nf.transpose();
            if (dv[f] == 0.) continue;
            for (int g = 0; g < np; g++){
                if (g == f || dv[g] == 0.) continue;
                *hess += prodExcept(f, g) * dv[f] * dv[g] * nf * fGluePlanes[g].first.transpose();
            }
        }
    }
    return value;
}

int Arlequin::LocateLocal(const VecDouble &x, VecDouble *xi){
    const Vec3 p = ToVec3(x);
    VecDouble xiLoc;
    for (int iel : VolumeElements(1)){
        const auto &box = fBox[1][iel];
        const REAL tol = kTol * std::max(1., (box[1] - box[0]).maxCoeff());
        bool inBox = true;
        for (int d = 0; d < fDim; d++) if (p[d] < box[0][d] - tol || p[d] > box[1][d] + tol) inBox = false;
        if (!inBox) continue;
        if (InverseMap(fPrimal[1]->ElementVec()[iel], x, xiLoc)){
            if (xi) *xi = xiLoc;
            return iel;
        }
    }
    return -1;
}

//------------------------------------------------------------------------------
//-------------------------------WEIGHT FUNCTIONS-------------------------------
//------------------------------------------------------------------------------

REAL Arlequin::RampWeight(REAL d){
    const REAL l = fRampLength > 0. ? fRampLength : fGlueZoneThickness;
    if (d >= l * (1. - 1.e-10)) return 1. - fEpsilon;
    return (1. - fEpsilon) * std::max(d, 0.) / l;
}

void Arlequin::ComputeVertexWeights(){
    // ramp of the distance at the vertices of the gluing elements, 1 - eps at the vertices of the
    // other local elements: the weights vary only in the gluing zone, where the multipliers take
    // the term grad(alpha_1) . grad(u) of the weighted equations (a weight that varies outside the
    // gluing zone makes the models inconsistent). The ramp ends at the inner boundary of the gluing
    // zone (its smallest distance to the gluing boundary), so its slope is the same in the whole
    // zone and the exact multiplier -grad(alpha_1) . grad(u) is smooth there (a change of slope
    // makes it discontinuous across the local elements, which the continuous multipliers cannot
    // represent: with non-matching meshes this spoils the rates of high order elements)
    GeoMesh *gmesh = fPrimal[1]->Reference();
    fVertexWeight.assign(gmesh->NodeVec().size(), 1. - fEpsilon);
    std::vector<char> outside(gmesh->NodeVec().size(), 0);
    for (int iel : VolumeElements(1)){
        if (fIsGluing[iel]) continue;
        GeoElement *gel = fPrimal[1]->ElementVec()[iel]->Reference();
        for (int i = 0; i < gel->NCornerNodes(); i++) outside[gel->getGeometricNodes()[i]] = 1;
    }
    fRampLength = 0.;
    for (int iel : fGluingElements){
        GeoElement *gel = fPrimal[1]->ElementVec()[iel]->Reference();
        for (int i = 0; i < gel->NCornerNodes(); i++){
            const int node = gel->getGeometricNodes()[i];
            if (!outside[node]) continue;
            const REAL d = GlueDistance(gmesh->NodeVec()[node]->getCoordinates());
            fRampLength = fRampLength > 0. ? std::min(fRampLength, d) : d;
        }
    }
    if (fRampLength <= 0.) fRampLength = fGlueZoneThickness;
    for (int iel : fGluingElements){
        GeoElement *gel = fPrimal[1]->ElementVec()[iel]->Reference();
        for (int i = 0; i < gel->NCornerNodes(); i++){
            const int node = gel->getGeometricNodes()[i];
            if (!outside[node]) fVertexWeight[node] = RampWeight(GlueDistance(gmesh->NodeVec()[node]->getCoordinates()));
        }
    }
}

REAL Arlequin::LocalWeightInElement(int iel, const VecDouble &xi, Eigen::Vector3d *grad, Eigen::Matrix3d *hess){
    if (grad) grad->setZero();
    if (hess) hess->setZero();
    if (fWeightType == ArlequinWeightType::kConstant) return fIsGluing[iel] ? 0.5 : 1. - fEpsilon;
    Element *el = fPrimal[1]->ElementVec()[iel];
    GeoElement *gel = el->Reference();
    if (fWeightType == ArlequinWeightType::kSmooth){
        if (!fIsGluing[iel]) return 1. - fEpsilon;
        IntPointData &data = el->IntegrationData();
        data.fAdimCoord = xi;
        gel->ComputeJacobian(data);
        return SmoothWeight(ToVec3(data.fX), grad, hess);
    }
    VecDouble N, wv(gel->NCornerNodes());
    MatrixDouble dN;
    std::vector<MatrixDouble> d2N;
    for (int c = 0; c < wv.size(); c++) wv[c] = fVertexWeight[gel->getGeometricNodes()[c]];
    VertexFunctions(gel, xi, N, dN, hess ? &d2N : nullptr);
    if (grad || hess){
        IntPointData &data = el->IntegrationData();
        data.fAdimCoord = xi;
        gel->ComputeJacobian(data);
        const MatrixDouble A = ParametricToSpatial(el);
        if (grad) *grad = A.transpose() * (dN * wv);
        if (hess){
            MatrixDouble H = MatrixDouble::Zero(el->Dimension(), el->Dimension());
            for (int c = 0; c < wv.size(); c++) H += wv[c] * d2N[c];
            *hess = A.transpose() * H * A;
        }
    }
    return N.dot(wv);
}

bool Arlequin::ConstantLocalWeight(int iel, REAL &value){
    if (fWeightType == ArlequinWeightType::kConstant){
        value = fIsGluing[iel] ? 0.5 : 1. - fEpsilon;
        return true;
    }
    if (fWeightType == ArlequinWeightType::kSmooth){
        value = 1. - fEpsilon;
        return !fIsGluing[iel];
    }
    GeoElement *gel = fPrimal[1]->ElementVec()[iel]->Reference();
    value = fVertexWeight[gel->getGeometricNodes()[0]];
    for (int c = 1; c < gel->NCornerNodes(); c++){
        if (std::fabs(fVertexWeight[gel->getGeometricNodes()[c]] - value) > 1.e-14) return false;
    }
    return true;
}

REAL Arlequin::LocalWeight(const VecDouble &x){
    VecDouble xi;
    const int iel = LocateLocal(x, &xi);
    if (iel < 0) return 0.;
    return LocalWeightInElement(iel, xi);
}

REAL Arlequin::GlobalWeight(const VecDouble &x){
    return 1. - LocalWeight(x);
}

VecDouble Arlequin::LocalWeightGradient(const VecDouble &x){
    VecDouble xi;
    const int iel = LocateLocal(x, &xi);
    if (iel < 0) return VecDouble::Zero(3);
    Vec3 g;
    LocalWeightInElement(iel, xi, &g);
    return ToVecDouble(g);
}

//------------------------------------------------------------------------------
//------------------------------MULTIPLIER MESH---------------------------------
//------------------------------------------------------------------------------

void Arlequin::SelectGluingElements(){
    CompMesh *local = fPrimal[1];
    GeoMesh *localGeo = local->Reference();

    // gluing zone: local elements whose nodes are all in it
    fGluingElements.clear();
    fIsGluing.assign(local->NElements(), 0);
    for (int iel : VolumeElements(1)){
        GeoElement *gel = local->ElementVec()[iel]->Reference();
        bool inside = true;
        for (int i = 0; i < gel->NGeometricNodes() && inside; i++){
            const VecDouble &x = localGeo->NodeVec()[gel->getGeometricNodes()[i]]->getCoordinates();
            inside = GlueDistance(x) <= fGlueZoneThickness * (1. + 1.e-8) + kTol;
        }
        if (inside){
            fGluingElements.push_back(iel);
            fIsGluing[iel] = 1;
        }
    }
    if (fGluingElements.empty()){
        std::cout << "Arlequin: no local element in the gluing zone (thickness smaller than the elements?)\n";
        PanicButton();
    }
}

void Arlequin::BuildMultiplierMesh(){
    // elements of the model that gives the multiplier space: the local gluing elements, or the
    // global elements that intersect the gluing zone (with positive measure)
    const bool fromLocal = fMultiplierSpace == ArlequinMultiplierSpace::kLocal;
    CompMesh *source = fPrimal[fromLocal ? 1 : 0];
    GeoMesh *sourceGeo = source->Reference();
    fMultiplierSource.clear();
    if (fromLocal){
        fMultiplierSource = fGluingElements;
    } else {
        for (int ig : VolumeElements(0)){
            for (const auto &[il, ip] : fGlobalPieces[ig]){
                if (fIsGluing[il]){
                    fMultiplierSource.push_back(ig);
                    break;
                }
            }
        }
    }

    // geometric mesh of the multipliers: copies of the source elements (same node order, so the
    // parametric coordinates of a multiplier element are those of its source element) with only
    // the nodes they use (an isoparametric mesh creates a connect per node)
    delete fMultiplierGeoMesh;
    fMultiplierGeoMesh = new GeoMesh();
    fMultiplierGeoMesh->SetDimension(source->Dimension());
    std::map<int,int> nodeMap;
    for (int iel : fMultiplierSource){
        GeoElement *gel = source->ElementVec()[iel]->Reference();
        for (int i = 0; i < gel->NGeometricNodes(); i++){
            const int node = gel->getGeometricNodes()[i];
            if (nodeMap.count(node)) continue;
            VecDouble x = sourceGeo->NodeVec()[node]->getCoordinates();
            const int index = static_cast<int>(fMultiplierGeoMesh->NodeVec().size());
            fMultiplierGeoMesh->NodeVec().push_back(new Node(x, index));
            nodeMap[node] = index;
        }
    }
    const int matid = 1;
    for (int iel : fMultiplierSource){
        GeoElement *gel = source->ElementVec()[iel]->Reference();
        VecInt nodes(gel->NGeometricNodes());
        for (int i = 0; i < nodes.size(); i++) nodes[i] = nodeMap[gel->getGeometricNodes()[i]];
        const int index = static_cast<int>(fMultiplierGeoMesh->ElementVec().size());
        fMultiplierGeoMesh->ElementVec().push_back(CopyGeoElement(gel, index, nodes, fMultiplierGeoMesh, matid));
    }
    GmshTools::BuildNeighbourInformation(fMultiplierGeoMesh);

    // computational mesh of the multipliers: the space of the source mesh
    delete fMeshVector[2];
    CompMesh *mult = new CompMesh(fMultiplierGeoMesh, source->GetApproxType());
    mult->Dimension() = source->Dimension();
    mult->SetDefaultOrder(source->GetDefaultOrder());
    mult->InsertMaterial(new ArlequinMultiplier(matid, source->Dimension(), source->NState()));
    mult->AutoBuild();
    fMeshVector[2] = mult;
}

std::vector<std::tuple<int,int,const Arlequin::Cell *>> Arlequin::MultiplierPieces(int im) const {
    std::vector<std::tuple<int,int,const Cell *>> pieces;
    const int iel = fMultiplierSource[im];
    if (fMultiplierSpace == ArlequinMultiplierSpace::kLocal){
        for (const Piece &piece : fLocalPieces[iel]) pieces.emplace_back(iel, piece.global, &piece.cell);
    } else {
        for (const auto &[il, ip] : fGlobalPieces[iel]){
            if (fIsGluing[il]) pieces.emplace_back(il, iel, &fLocalPieces[il][ip].cell);
        }
    }
    return pieces;
}

//------------------------------------------------------------------------------
//---------------------------INTERSECTIONS AND RULES----------------------------
//------------------------------------------------------------------------------

void Arlequin::ComputeIntersections(){
    // intersections of every local element with the global elements whose bounding box overlaps
    CompMesh *global = fPrimal[0], *local = fPrimal[1];
    const std::vector<int> globalEls = VolumeElements(0), localEls = VolumeElements(1);
    fLocalPieces.assign(local->NElements(), {});
    fGlobalPieces.assign(global->NElements(), {});
    std::vector<std::vector<HalfSpace>> halfSpaces(global->NElements());
    for (int ig : globalEls) halfSpaces[ig] = ElementHalfSpaces(global->ElementVec()[ig]->Reference());
    for (int il : localEls){
        GeoElement *gl = local->ElementVec()[il]->Reference();
        const Polytope Pl = ElementPolytope(gl);
        const REAL measure = MakeCell(Pl).measure;
        const auto &bl = fBox[1][il];
        const REAL size = (bl[1] - bl[0]).maxCoeff();
        const REAL tol = kTol * size;
        REAL covered = 0.;
        for (int ig : globalEls){
            const auto &bg = fBox[0][ig];
            bool overlap = true;
            for (int d = 0; d < fDim; d++){
                if (std::min(bl[1][d], bg[1][d]) - std::max(bl[0][d], bg[0][d]) <= tol) overlap = false;
            }
            if (!overlap) continue;
            Polytope P = Pl;
            for (const HalfSpace &h : halfSpaces[ig]) Clip(P, h, tol);
            Piece piece;
            piece.global = ig;
            piece.cell = MakeCell(P);
            if (piece.cell.measure <= 1.e-12 * measure) continue;
            covered += piece.cell.measure;
            fGlobalPieces[ig].push_back({il, static_cast<int>(fLocalPieces[il].size())});
            fLocalPieces[il].push_back(piece);
        }
        if (std::fabs(covered - measure) > 1.e-8 * measure){
            std::cout << "Arlequin: local element " << il << " is not covered by the global mesh ("
                      << covered / measure << " of its measure)\n";
            PanicButton();
        }
    }
}

void Arlequin::SetWeightFunctions(){
    // extra degree of the rules for the products with alpha_1 (total, per direction): exact for the
    // smooth weights in boxes (each ramp is a cubic of one coordinate) and where a single ramp is
    // active (3 * dim would be exact everywhere, but makes the collapsed rules of the simplices huge)
    const bool smooth = fWeightType == ArlequinWeightType::kSmooth;
    const int extraTotal = smooth ? 3 : 0, extraDir = smooth ? 3 : 0;

    // local elements: alpha_1 at the points of their rules (a polynomial in each element); the
    // smooth weights (cubic in each direction) need rules of higher degree in the gluing elements
    // (el: element of the coupled field, for the geometry; elW: element of the model, whose rule
    // and weights are set: the same element, or the mixed element whose first sub-element is el)
    for (int il : VolumeElements(1)){
        Element *el = fPrimal[1]->ElementVec()[il];
        Element *elW = fMeshVector[1]->ElementVec()[il];
        VecDouble xi(fDim);
        if (smooth && fIsGluing[il]){
            const int p1 = ElementOrder(el, fPrimal[1]->GetDefaultOrder());
            std::vector<Vec3> pts;
            std::vector<REAL> wts;
            CellRule(ElementCell(el->Reference()), fDim, 2 * TotalDegree(el, p1) + fDim + 2 + extraTotal, 2 * p1 + 2 + extraDir, pts, wts);
            MatrixDouble P(pts.size(), fDim);
            VecDouble W(pts.size());
            for (size_t q = 0; q < pts.size(); q++){
                InverseMap(el, ToVecDouble(pts[q]), xi);
                P.row(q) = xi.head(fDim).transpose();
                W[q] = wts[q] / el->IntegrationData().fJacA0;
            }
            elW->SetIntegrationRule(P, W);
        }
        for (int ip = 0; ip < elW->getNumberOfIntegrationPoints(); ip++){
            for (int k = 0; k < fDim; k++) xi[k] = elW->IntegPointCoordinate(ip, k);
            elW->setIntegPointWeightFunction(ip, LocalWeightInElement(il, xi));
        }
    }

    // global elements: 1 outside the local model; composite rules where they overlap it
    CompMesh *global = fPrimal[0];
    for (int ig : VolumeElements(0)){
        Element *el0 = global->ElementVec()[ig];
        Element *el0W = fMeshVector[0]->ElementVec()[ig];
        const int npts0 = el0W->getNumberOfIntegrationPoints();
        const auto &pieces = fGlobalPieces[ig];
        if (pieces.empty()){
            for (int ip = 0; ip < npts0; ip++) el0W->setIntegPointWeightFunction(ip, 1.);
            continue;
        }
        const REAL measure = ElementCell(el0->Reference()).measure;
        REAL covered = 0., value = 0., first = 0.;
        bool constant = true;
        for (size_t k = 0; k < pieces.size(); k++){
            covered += fLocalPieces[pieces[k].first][pieces[k].second].cell.measure;
            if (!ConstantLocalWeight(pieces[k].first, value)) constant = false;
            if (k == 0) first = value;
            else if (std::fabs(value - first) > 1.e-14) constant = false;
        }
        const bool full = std::fabs(covered - measure) <= 1.e-9 * measure;
        if (full && constant){
            for (int ip = 0; ip < npts0; ip++) el0W->setIntegPointWeightFunction(ip, 1. - first);
            continue;
        }

        // composite rule: the rule of the element (weight 1, unless it is covered) and the rules of
        // its intersections with the local elements (weight -alpha_1, or 1 - alpha_1 if covered)
        std::vector<VecDouble> points;
        std::vector<REAL> weights, alphas;
        VecDouble xi(fDim);
        if (!full){
            for (int ip = 0; ip < npts0; ip++){
                for (int k = 0; k < fDim; k++) xi[k] = el0W->IntegPointCoordinate(ip, k);
                points.push_back(xi);
                weights.push_back(el0W->IntegPointWeight(ip));
                alphas.push_back(1.);
            }
        }
        const int p0 = ElementOrder(el0, global->GetDefaultOrder());
        const int t0 = TotalDegree(el0, p0);
        std::vector<Vec3> pts;
        std::vector<REAL> wts;
        VecDouble xi1;
        for (const auto &[il, ip] : pieces){
            Element *el1 = fPrimal[1]->ElementVec()[il];
            CellRule(fLocalPieces[il][ip].cell, fDim, 2 * t0 + fDim + 2 + extraTotal, 2 * p0 + 2 + extraDir, pts, wts);
            for (size_t q = 0; q < pts.size(); q++){
                const VecDouble x = ToVecDouble(pts[q]);
                InverseMap(el0, x, xi);
                const REAL detJ = el0->IntegrationData().fJacA0;
                InverseMap(el1, x, xi1);
                const REAL a1 = LocalWeightInElement(il, xi1);
                points.push_back(xi);
                weights.push_back(wts[q] / detJ);
                alphas.push_back(full ? 1. - a1 : -a1);
            }
        }
        MatrixDouble P(points.size(), fDim);
        VecDouble W(points.size());
        for (size_t q = 0; q < points.size(); q++){
            P.row(q) = points[q].head(fDim).transpose();
            W[q] = weights[q];
        }
        el0W->SetIntegrationRule(P, W);
        for (size_t q = 0; q < points.size(); q++) el0W->setIntegPointWeightFunction(q, alphas[q]);
    }
}

//------------------------------------------------------------------------------
//-----------------------------------ASSEMBLY-----------------------------------
//------------------------------------------------------------------------------

void Arlequin::AssembleCoupling(MatrixType *mat, const int start[3], bool matrix, bool rhs, bool incremental){
    // the coupling has no external force: no right hand side for the total form K U = F
    if (!incremental) rhs = false;
    if (!matrix && !rhs) return;
    CompMesh *global = fPrimal[0], *local = fPrimal[1], *mult = fMeshVector[2];
    const int ns = mult->NState();

    // stabilization: residuals of the models of the Poisson problem (-Laplacian(u) = f)
    const bool stab = fStabilization != ArlequinStabilization::kNone;
    const bool gradStab = fStabilization == ArlequinStabilization::kResidualGradient;
    Poisson *poisson = dynamic_cast<Poisson *>(local->ElementVec()[fGluingElements[0]]->GetWeakForm());
    if (stab && (!poisson || ns != 1)){
        std::cout << "Arlequin: the stabilization is implemented for the Poisson problem only\n";
        PanicButton();
    }
    // weights of the residuals of the local (w1) and global (w0) models
    const REAL w1 = fStabResidual == ArlequinResidual::kGlobal ? 0. : (fStabResidual == ArlequinResidual::kBoth ? 0.5 : 1.);
    const REAL w0 = fStabResidual == ArlequinResidual::kLocal ? 0. : (fStabResidual == ArlequinResidual::kBoth ? 0.5 : 1.);
    // derivatives of the multipliers from their polynomial fit: Laplacian (GLS) and gradient of the
    // Laplacian (gradient form) for the H1 coupling
    const bool fitL = stab && fK1 != 0.;

    // polynomial fits of the elements (stabilization), computed once per element
    std::map<Element *, PolyFit> fits;
    auto fitOf = [&fits](Element *el, int order) -> const PolyFit & {
        auto it = fits.find(el);
        if (it == fits.end()) it = fits.emplace(el, FitShapeFunctions(el, order)).first;
        return it->second;
    };

    // extra degree of the rules for the products with the derivatives of alpha_1 (smooth weights)
    const bool smooth = fWeightType == ArlequinWeightType::kSmooth && stab;
    const int extraTotal = smooth ? 3 : 0, extraDir = smooth ? 3 : 0;

    std::vector<int> eqL, eq1, eq0;
    MatrixDouble UL, U1, U0, GL, G1, G0;
    MatrixDouble gradL, hessL, glapL, grad1, hess1, glap1, grad0, hess0, glap0;
    MatrixDouble SLL;
    VecDouble lapL, phiL;
    VecDouble xiL, xi1, xi0;
    std::vector<Vec3> pts;
    std::vector<REAL> wts;
    Vec3 ga;
    Eigen::Matrix3d Ha;

    // coupling blocks of a multiplier element with a local or a global element: B (coupling
    // operator) and S (stabilization)
    struct Block {
        MatrixDouble B, S;
    };

    for (int im = 0; im < static_cast<int>(fMultiplierSource.size()); im++){
        Element *elL = mult->ElementVec()[im];
        GlobalEquations(elL, start[2], eqL);
        Coefficients(elL, ns, UL);
        const int nL = UL.cols();
        const int pL = ElementOrder(elL, mult->GetDefaultOrder());
        const int tL = TotalDegree(elL, pL);
        const REAL h = ElementSize(elL->Reference()) / pL;
        // tau = c h^2 (GLS), c h^4 (gradient of the residual: |grad(mu)| ~ |mu|/h, so both forms
        // have the same strength on the oscillating multipliers; with h^2 the gradient form would
        // perturb the gluing constraint by O(h^p) and lose one order), times k0 h^2 / (k0 h^2 + k1):
        // on the oscillating multipliers L(mu) ~ (k0 + k1/h^2) mu, so the H1 coupling would
        // otherwise be stabilized (and its constraint perturbed) much more than the L2 one; with this
        // factor the stabilization relative to the coupling operator is the same for both
        const REAL tau = (gradStab ? fStabCoef * std::pow(h, fGradTauPower) : fStabCoef * h * h)
                       * fK0 * h * h / (fK0 * h * h + fK1);

        // the Laplacian of the multipliers by the elements (FD) is replaced by the polynomial fit
        auto laplacian = [&](const VecDouble &xi){
            lapL.setZero(nL);
            if (!fitL) return;
            FitDerivatives(fitOf(elL, pL), xi, gradL, hessL, glapL);
            for (int i = 0; i < 3; i++) lapL += hessL.row(4*i).transpose();
        };

        // integration on the intersections of the gluing zone with the multiplier element: the
        // pieces (local gluing element il) x (global element ig) of its local element (multipliers
        // of the local model) or of its global element (multipliers of the global model)
        SLL.setZero(ns*nL, ns*nL);
        std::map<int,Block> blocks1, blocks0;
        for (const auto &[il, ig, cell] : MultiplierPieces(im)){
            Element *el1 = local->ElementVec()[il];
            Element *el0 = global->ElementVec()[ig];
            const int n1 = NShapeFunctions(el1), n0 = NShapeFunctions(el0);
            const int p1 = ElementOrder(el1, local->GetDefaultOrder()), p0 = ElementOrder(el0, global->GetDefaultOrder());
            const int t1 = TotalDegree(el1, p1), t0 = TotalDegree(el0, p0);
            Block &b1 = blocks1[il], &b0 = blocks0[ig];
            if (b1.B.size() == 0){
                b1.B.setZero(ns*nL, ns*n1);
                b1.S.setZero(ns*nL, ns*n1);
            }
            if (b0.B.size() == 0){
                b0.B.setZero(ns*nL, ns*n0);
                b0.S.setZero(ns*nL, ns*n0);
            }
            CellRule(*cell, fDim, tL + std::max(t1, t0) + fDim + 2 + extraTotal, pL + std::max(p1, p0) + 2 + extraDir, pts, wts);
            for (size_t q = 0; q < pts.size(); q++){
                const VecDouble x = ToVecDouble(pts[q]);
                InverseMap(elL, x, xiL);
                InverseMap(el1, x, xi1);
                InverseMap(el0, x, xi0);
                Evaluate(elL, xiL);
                Evaluate(el1, xi1);
                Evaluate(el0, xi0);
                GlobalGradients(elL, GL);
                GlobalGradients(el1, G1);
                GlobalGradients(el0, G0);
                phiL = elL->IntegrationData().fPhi;
                const VecDouble &phi1 = el1->IntegrationData().fPhi, &phi0 = el0->IntegrationData().fPhi;
                const REAL W = wts[q];
                for (int i = 0; i < nL; i++){
                    for (int j = 0; j < n1; j++){
                        const REAL c = W * (fK0 * phiL[i] * phi1[j] + fK1 * GL.col(i).dot(G1.col(j)));
                        for (int k = 0; k < ns; k++) b1.B(ns*i+k, ns*j+k) += c;
                    }
                    for (int j = 0; j < n0; j++){
                        const REAL c = W * (fK0 * phiL[i] * phi0[j] + fK1 * GL.col(i).dot(G0.col(j)));
                        for (int k = 0; k < ns; k++) b0.B(ns*i+k, ns*j+k) += c;
                    }
                }
                if (!stab) continue;

                // stabilization: w1 r_1 + w0 r_0, r_m = L(lambda) + grad(alpha_1) . grad(u_m)
                LocalWeightInElement(il, xi1, &ga, &Ha);
                const REAL c = tau * W;
                if (!gradStab){
                    // GLS: L(mu) (w1 r_1 + w0 r_0)
                    laplacian(xiL);
                    for (int i = 0; i < nL; i++){
                        const REAL Li = fK0 * phiL[i] - fK1 * lapL[i];
                        for (int j = 0; j < nL; j++) SLL(i,j) -= c * (w0 + w1) * Li * (fK0 * phiL[j] - fK1 * lapL[j]);
                        if (w1 != 0.) for (int j = 0; j < n1; j++) b1.S(i,j) -= c * w1 * Li * ga.dot(G1.col(j));
                        if (w0 != 0.) for (int j = 0; j < n0; j++) b0.S(i,j) -= c * w0 * Li * ga.dot(G0.col(j));
                    }
                } else {
                    // gradient of the residual: grad(mu) . (w1 grad(r_1) + w0 grad(r_0)),
                    // grad(r_m) = k0 grad(lambda) - k1 grad(Laplacian(lambda)) + H(u_m) grad(alpha_1) + H(alpha_1) grad(u_m)
                    if (fitL) FitDerivatives(fitOf(elL, pL), xiL, gradL, hessL, glapL);
                    if (w1 != 0.) FitDerivatives(fitOf(el1, p1), xi1, grad1, hess1, glap1);
                    if (w0 != 0.) FitDerivatives(fitOf(el0, p0), xi0, grad0, hess0, glap0);
                    for (int i = 0; i < nL; i++){
                        const Vec3 Di = GL.col(i);
                        for (int j = 0; j < nL; j++){
                            Vec3 Lj = fK0 * GL.col(j);
                            if (fitL) Lj -= fK1 * glapL.col(j);
                            SLL(i,j) -= c * (w0 + w1) * Di.dot(Lj);
                        }
                        if (w1 != 0.){
                            for (int j = 0; j < n1; j++){
                                const Eigen::Map<const Eigen::Matrix3d> Hj(hess1.col(j).data());
                                b1.S(i,j) -= c * w1 * Di.dot(Hj * ga + Ha * Vec3(G1.col(j)));
                            }
                        }
                        if (w0 != 0.){
                            for (int j = 0; j < n0; j++){
                                const Eigen::Map<const Eigen::Matrix3d> Hj(hess0.col(j).data());
                                b0.S(i,j) -= c * w0 * Di.dot(Hj * ga + Ha * Vec3(G0.col(j)));
                            }
                        }
                    }
                }
            }
        }

        // ---- global system: rows u_0 (+B0^T lambda), u_1 (-B1^T lambda),
        //      lambda ((B0 + S_L0) u_0 + (S_L1 - B1) u_1 + S_LL lambda = 0, written as residual)
        const VecDouble lambda = Eigen::Map<const VecDouble>(UL.data(), UL.size());
        VecDouble RL = -SLL * lambda;
        if (matrix){
            for (int i = 0; i < ns*nL; i++){
                for (int j = 0; j < ns*nL; j++){
                    REAL v = SLL(i,j);
                    if (v != 0.) mat->AddValueMatrix(eqL[i], eqL[j], v);
                }
            }
        }
        // sign: -1 for the local model, +1 for the global one
        auto assembleBlock = [&](Element *el, int startEq, const Block &b, REAL sign){
            std::vector<int> eq;
            MatrixDouble U;
            GlobalEquations(el, startEq, eq);
            Coefficients(el, ns, U);
            const VecDouble u = Eigen::Map<const VecDouble>(U.data(), U.size());
            const MatrixDouble KL = b.S + sign * b.B;
            RL -= KL * u;
            if (matrix){
                for (int i = 0; i < KL.rows(); i++){
                    for (int j = 0; j < KL.cols(); j++){
                        REAL v = KL(i,j), vt = sign * b.B(i,j);
                        if (v != 0.) mat->AddValueMatrix(eqL[i], eq[j], v);
                        if (vt != 0.) mat->AddValueMatrix(eq[j], eqL[i], vt);
                    }
                }
            }
            if (rhs){
                const VecDouble R = -sign * b.B.transpose() * lambda;
                for (int j = 0; j < R.size(); j++){
                    REAL v = R[j];
                    mat->AddValueRhs(eq[j], v);
                }
            }
        };
        for (const auto &[il, b] : blocks1) assembleBlock(local->ElementVec()[il], start[1], b, -1.);
        for (const auto &[ig, b] : blocks0) assembleBlock(global->ElementVec()[ig], start[0], b, 1.);
        if (rhs){
            for (int i = 0; i < ns*nL; i++){
                REAL v = RL[i];
                mat->AddValueRhs(eqL[i], v);
            }
        }
    }
}

//------------------------------------------------------------------------------
//--------------------------------POST PROCESSING-------------------------------
//------------------------------------------------------------------------------

VecDouble Arlequin::ComputeError(const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact){
    // errors[0..1]: Arlequin solution; [2..3]: u_0 outside the local model; [4..5]: u_1; [6]: gap
    VecDouble err = VecDouble::Zero(7);
    const int ns = fPrimal[0]->NState();
    VecDouble uex(std::max(3, ns)), xi, xi1;
    MatrixDouble duex(3, std::max(3, ns));
    MatrixDouble U, U0, U1, G;
    std::vector<Vec3> pts;
    std::vector<REAL> wts;

    // integrates over a cell of the element el the squared errors of el (all the components)
    auto integrate = [&](Element *el, int order, const Cell &cell, REAL &eL2, REAL &eH1){
        Coefficients(el, ns, U);
        CellRule(cell, fDim, 2 * TotalDegree(el, order) + 6, 2 * order + 6, pts, wts);
        for (size_t q = 0; q < pts.size(); q++){
            InverseMap(el, ToVecDouble(pts[q]), xi);
            Evaluate(el, xi);
            const IntPointData &d = el->IntegrationData();
            GlobalGradients(el, G);
            uex.setZero();
            duex.setZero();
            exact(d.fX, uex, duex);
            // u_k and du(d,k) = du_k/dx_d
            const VecDouble u = U * d.fPhi;
            const MatrixDouble du = G * U.transpose();
            eL2 += (u - uex.head(ns)).squaredNorm() * wts[q];
            eH1 += (du - duex.leftCols(ns)).squaredNorm() * wts[q];
        }
    };

    // u_0 on the parts of its elements outside the local model: the element minus its
    // intersections with the local elements
    CompMesh *global = fPrimal[0], *local = fPrimal[1];
    for (int ig : VolumeElements(0)){
        Element *el = global->ElementVec()[ig];
        const int p = ElementOrder(el, global->GetDefaultOrder());
        REAL eL2 = 0., eH1 = 0., iL2 = 0., iH1 = 0.;
        integrate(el, p, ElementCell(el->Reference()), eL2, eH1);
        for (const auto &[il, ip] : fGlobalPieces[ig]) integrate(el, p, fLocalPieces[il][ip].cell, iL2, iH1);
        err[2] += std::max(0., eL2 - iL2);
        err[3] += std::max(0., eH1 - iH1);
    }
    // u_1 in the local model
    for (int il : VolumeElements(1)){
        Element *el = local->ElementVec()[il];
        integrate(el, ElementOrder(el, local->GetDefaultOrder()), ElementCell(el->Reference()), err[4], err[5]);
    }
    // gap u_0 - u_1 in the gluing zone
    for (int il : fGluingElements){
        Element *el1 = local->ElementVec()[il];
        Coefficients(el1, ns, U1);
        const int p1 = ElementOrder(el1, local->GetDefaultOrder());
        for (const Piece &piece : fLocalPieces[il]){
            Element *el0 = global->ElementVec()[piece.global];
            Coefficients(el0, ns, U0);
            const int p0 = ElementOrder(el0, global->GetDefaultOrder());
            CellRule(piece.cell, fDim, TotalDegree(el1, p1) + TotalDegree(el0, p0) + 4, p1 + p0 + 4, pts, wts);
            for (size_t q = 0; q < pts.size(); q++){
                const VecDouble x = ToVecDouble(pts[q]);
                InverseMap(el1, x, xi1);
                Evaluate(el1, xi1);
                const VecDouble u1 = U1 * el1->IntegrationData().fPhi;
                InverseMap(el0, x, xi);
                Evaluate(el0, xi);
                const VecDouble u0 = U0 * el0->IntegrationData().fPhi;
                err[6] += (u0 - u1).squaredNorm() * wts[q];
            }
        }
    }
    err[0] = err[2] + err[4];
    err[1] = err[3] + err[5];
    for (int k = 0; k < err.size(); k++) err[k] = std::sqrt(err[k]);
    return err;
}

REAL Arlequin::MultiplierError(const std::function<REAL(const VecDouble &)> &lambdaExact){
    REAL err = 0.;
    MatrixDouble UL;
    VecDouble xi;
    std::vector<Vec3> pts;
    std::vector<REAL> wts;
    // on the intersections of the multiplier elements with the gluing zone
    CompMesh *mult = fMeshVector[2];
    for (int im = 0; im < static_cast<int>(fMultiplierSource.size()); im++){
        Element *el = mult->ElementVec()[im];
        Coefficients(el, mult->NState(), UL);
        const int p = ElementOrder(el, mult->GetDefaultOrder());
        for (const auto &[il, ig, cell] : MultiplierPieces(im)){
            CellRule(*cell, fDim, 2 * TotalDegree(el, p) + 6, 2 * p + 6, pts, wts);
            for (size_t q = 0; q < pts.size(); q++){
                InverseMap(el, ToVecDouble(pts[q]), xi);
                Evaluate(el, xi);
                const IntPointData &d = el->IntegrationData();
                const REAL e = UL.row(0).dot(d.fPhi) - lambdaExact(d.fX);
                err += e * e * wts[q];
            }
        }
    }
    return std::sqrt(err);
}

void Arlequin::PrintResults(const std::string &prefix,
                            const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact,
                            const std::function<REAL(const VecDouble &)> &lambdaExact, int npts){
    // .vtu files of the three models
    const char *names[3] = {"_global", "_local", "_multiplier"};
    for (int imesh = 0; imesh < 3; imesh++){
        CompMesh *cmesh = fMeshVector[imesh];
        std::vector<std::string> scalnames, vecnames;
        bool printable = true;
        if (imesh == 2){
            for (auto &mat : cmesh->MaterialVector()){
                auto *wf = dynamic_cast<ArlequinMultiplier *>(mat.second);
                if (wf) wf->SetExactMultiplier(lambdaExact);
            }
            if (cmesh->NState() == 1){
                scalnames = {"Multiplier"};
                vecnames = {"MultiplierDerivative"};
                if (lambdaExact) scalnames.insert(scalnames.end(), {"ExactMultiplier", "MultiplierError"});
            } else {
                // vector multipliers (e.g. of the displacements of elasticity)
                vecnames = {"Multiplier"};
            }
        } else {
            // names of the variables of the volume weak forms: Poisson, or the weak forms of the
            // Elasticity module (displacements; pressure of the mixed formulation; exact values if
            // the weak form has the exact solution)
            WeakForm *volume = nullptr;
            for (auto &mat : cmesh->MaterialVector()){
                if (!mat.second || mat.second->Dimension() != cmesh->Dimension()) continue;
                if (!volume) volume = mat.second;
                else if (volume->Type() != mat.second->Type()) printable = false;
            }
            if (!volume) printable = false;
            else if (dynamic_cast<Poisson *>(volume)){
                scalnames = {"Solution"};
                vecnames = {"Derivative"};
                if (exact){
                    scalnames.push_back("ExactSolution");
                    vecnames.push_back("ExactDerivative");
                }
            } else {
                const bool hasExact = static_cast<bool>(volume->GetExactSolution());
                switch (volume->Type()){
                    case WeakFormType::kMixedElasticity:
                        scalnames = {"Pressure"};
                        if (hasExact) scalnames.push_back("ExactPressure");
                        [[fallthrough]];
                    case WeakFormType::kElasticity2D:
                    case WeakFormType::kElasticity3D:
                    case WeakFormType::kTransientElasticity2D:
                    case WeakFormType::kElasticityPositional2D:
                        vecnames = {"Displacement"};
                        if (hasExact) vecnames.push_back("ExactDisplacement");
                        break;
                    default:
                        printable = false;
                }
            }
        }
        if (!printable){
            std::cout << "Arlequin::PrintResults: .vtu output implemented for the Poisson and elasticity weak forms only\n";
            continue;
        }
        VTUGenerator::PrintResults(cmesh, prefix + names[imesh], scalnames, vecnames);
    }
    if (fDim != 1) return;

    // sampled values of the three models
    std::ofstream out(prefix + ".dat");
    out << std::scientific << std::setprecision(10);
    const char *titles[3] = {"global model u_0", "local model u_1", "Lagrange multiplier lambda"};
    MatrixDouble U, G;
    VecDouble xi(1), u(3);
    MatrixDouble du(3,3);
    for (int imesh = 0; imesh < 3; imesh++){
        CompMesh *cmesh = imesh < 2 ? fPrimal[imesh] : fMeshVector[2];
        if (imesh > 0) out << "\n\n";
        out << "# " << titles[imesh] << "\n# x value derivative weight exact exact_derivative\n";
        for (int iel = 0; iel < cmesh->NElements(); iel++){
            Element *el = cmesh->ElementVec()[iel];
            if (!el || el->Dimension() != cmesh->Dimension()) continue;
            Coefficients(el, cmesh->NState(), U);
            const int il = imesh == 1 ? iel : -1;
            for (int ip = 0; ip <= npts; ip++){
                xi[0] = -1. + 2. * ip / npts;
                Evaluate(el, xi);
                GlobalGradients(el, G);
                const IntPointData &d = el->IntegrationData();
                const VecDouble x = d.fX;
                const REAL value = U.row(0).dot(d.fPhi);
                const REAL deriv = U.row(0).dot(G.row(0));
                const REAL weight = imesh == 0 ? GlobalWeight(x) : (imesh == 1 ? LocalWeightInElement(il, xi) : LocalWeight(x));
                REAL ex = 0., dex = 0.;
                if (imesh < 2 && exact){
                    u.setZero();
                    du.setZero();
                    exact(x, u, du);
                    ex = u[0];
                    dex = du(0,0);
                } else if (imesh == 2 && lambdaExact){
                    ex = lambdaExact(x);
                }
                out << x[0] << " " << value << " " << deriv << " " << weight << " " << ex << " " << dex << "\n";
            }
            out << "\n";
        }
    }
}
