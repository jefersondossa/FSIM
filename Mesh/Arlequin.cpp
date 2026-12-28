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

/// Gradients of the shape functions in the global coordinates (3 x nphi). The derivatives of the
/// integration data are taken along the local axes of the element: for a line, along its unit
/// tangent, whose orientation follows the element nodes
void GlobalGradients(Element *el, MatrixDouble &G){
    const IntPointData &data = el->IntegrationData();
    const int nphi = data.fPhi.size();
    G.setZero(3, nphi);
    if (el->Dimension() != 1){
        std::cout << "Arlequin: only one dimensional elements are implemented\n";
        PanicButton();
    }
    Eigen::Vector3d t = data.fAxes0.col(0).head(3);
    t /= t.norm();
    for (int a = 0; a < nphi; a++) G.col(a) = t * data.fDPhiX0(0,a);
}

/// Laplacian of the shape functions (only lines: second derivative along the tangent, which does
/// not depend on its orientation)
void Laplacian(Element *el, VecDouble &lap){
    const IntPointData &data = el->IntegrationData();
    lap = data.fD2PhiX0.row(0).transpose();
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

/// Derivatives d^k phi / dx^k (k = 0..3: rows of D) of the shape functions of a line at the
/// parametric point xi, exact for polynomial shape functions of degree <= order on a straight
/// element with an affine map (the shape functions and the coordinate are fitted by polynomials at
/// order+1 Chebyshev-Lobatto points). The integration data of el is left evaluated at xi
void ShapeDerivatives1D(Element *el, REAL xi, int order, MatrixDouble &D){
    const int m = std::max(order, 1) + 1;
    VecDouble pt(1), X(m);
    MatrixDouble V(m, m), P;
    for (int j = 0; j < m; j++){
        const REAL s = -std::cos(M_PI * j / (m - 1));
        pt[0] = s;
        Evaluate(el, pt);
        const IntPointData &d = el->IntegrationData();
        if (j == 0) P.resize(m, d.fPhi.size());
        P.row(j) = d.fPhi.transpose();
        X[j] = d.fX[0];
        REAL pw = 1.;
        for (int k = 0; k < m; k++){
            V(j,k) = pw;
            pw *= s;
        }
    }
    Eigen::PartialPivLU<MatrixDouble> lu(V);
    const MatrixDouble C = lu.solve(P);  // monomial coefficients of the shape functions
    const VecDouble cx = lu.solve(X);    // and of the coordinate x(xi)
    REAL dxdxi = 0., d2xdxi2 = 0.;
    for (int k = 1; k < m; k++) dxdxi += k * cx[k] * std::pow(xi, k - 1);
    for (int k = 2; k < m; k++) d2xdxi2 += k * (k - 1) * cx[k] * std::pow(xi, k - 2);
    if (std::fabs(d2xdxi2) > 1.e-8 * std::fabs(dxdxi)){
        std::cout << "Arlequin: the derivatives of the residual gradient stabilization need elements with an affine map\n";
        PanicButton();
    }
    D.setZero(4, C.cols());
    for (int dd = 0; dd < 4; dd++){
        for (int k = dd; k < m; k++){
            REAL f = 1.;
            for (int q = 0; q < dd; q++) f *= (k - q);
            D.row(dd) += f * std::pow(xi, k - dd) * C.row(k);
        }
        D.row(dd) /= std::pow(dxdxi, dd);
    }
    pt[0] = xi;
    Evaluate(el, pt);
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

const REAL kTol = 1.e-10;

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
    for (int imesh = 0; imesh < 2; imesh++){
        if (fMeshVector[imesh]->Dimension() != 1){
            std::cout << "Arlequin: only one dimensional problems are implemented\n";
            PanicButton();
        }
    }
    if (fMeshVector[0]->NState() != fMeshVector[1]->NState()){
        std::cout << "Arlequin: the global and the local models must have the same state variables\n";
        PanicButton();
    }
    if (fGlueZoneThickness <= 0.){
        std::cout << "Arlequin: the thickness of the gluing zone must be positive\n";
        PanicButton();
    }

    for (int imesh = 0; imesh < 2; imesh++){
        fBox[imesh].assign(fMeshVector[imesh]->NElements(), {0.,0.});
        for (int iel : VolumeElements(imesh)) fBox[imesh][iel] = ElementBox(fMeshVector[imesh]->ElementVec()[iel]);
    }

    ComputeGlueBoundary();
    BuildMultiplierMesh();
    SetWeightFunctions();
    ComputeIntersections();

    std::cout << "ARLEQUIN - gluing zone: " << fMultiplierToLocal.size() << " elements, "
              << fMeshVector[2]->NGlobalDOF() << " multiplier DOFs, " << NIntersections()
              << " intersections with the global elements" << std::endl;
}

std::vector<int> Arlequin::VolumeElements(int imesh){
    std::vector<int> els;
    CompMesh *cmesh = fMeshVector[imesh];
    for (int iel = 0; iel < cmesh->NElements(); iel++){
        Element *el = cmesh->ElementVec()[iel];
        if (el && el->Dimension() == cmesh->Dimension()) els.push_back(iel);
    }
    return els;
}

std::pair<REAL,REAL> Arlequin::ElementBox(Element *el){
    GeoMesh *gmesh = el->Reference()->Mesh();
    REAL xmin = 1.e300, xmax = -1.e300;
    for (int i = 0; i < el->Reference()->NGeometricNodes(); i++){
        const REAL x = gmesh->NodeVec()[el->Reference()->getGeometricNodes()[i]]->getCoordinateValue(0);
        xmin = std::min(xmin, x);
        xmax = std::max(xmax, x);
    }
    return {xmin, xmax};
}

int Arlequin::NIntersections() const {
    int n = 0;
    for (const auto &v : fIntersections) n += static_cast<int>(v.size());
    return n;
}

//------------------------------------------------------------------------------
//------------------------------------GEOMETRY----------------------------------
//------------------------------------------------------------------------------

bool Arlequin::InverseMap(Element *el, const VecDouble &x, VecDouble &xi){
    // Newton iterations on x(xi) = x, along the tangent of the line
    IntPointData &data = el->IntegrationData();
    xi.setZero(el->Dimension());
    for (int it = 0; it < 30; it++){
        data.fAdimCoord = xi;
        el->Reference()->ComputeJacobian(data);
        const Eigen::Vector3d t = data.fAxes0.col(0).head(3);
        Eigen::Vector3d dx;
        for (int k = 0; k < 3; k++) dx[k] = (k < x.size() ? x[k] : 0.) - data.fX[k];
        const REAL dxi = t.dot(dx) / t.squaredNorm();
        xi[0] += dxi;
        if (std::fabs(dxi) < 1.e-14) break;
    }
    return xi[0] >= -1. - 1.e-8 && xi[0] <= 1. + 1.e-8;
}

void Arlequin::ComputeGlueBoundary(){
    fGlueBoundary.clear();
    CompMesh *local = fMeshVector[1];
    GeoMesh *gmesh = local->Reference();
    if (!fGlueMatID.empty()){
        // the geometric elements (points) of the given materials
        for (GeoElement *gel : gmesh->ElementVec()){
            if (!gel || fGlueMatID.find(gel->Material()) == fGlueMatID.end()) continue;
            if (gel->Dimension() != 0){
                std::cout << "Arlequin: in 1D the gluing boundary is made of points\n";
                PanicButton();
            }
            fGlueBoundary.push_back(gmesh->NodeVec()[gel->getGeometricNodes()[0]]->getCoordinates());
        }
    } else {
        // the boundary of the local mesh: corners that belong to a single element
        std::map<int,int> count;
        for (int iel : VolumeElements(1)){
            GeoElement *gel = local->ElementVec()[iel]->Reference();
            for (int i = 0; i < gel->NCornerNodes(); i++) count[gel->getGeometricNodes()[i]]++;
        }
        for (auto &[node, n] : count){
            if (n == 1) fGlueBoundary.push_back(gmesh->NodeVec()[node]->getCoordinates());
        }
    }
    if (fGlueBoundary.empty()){
        std::cout << "Arlequin: the gluing boundary is empty\n";
        PanicButton();
    }
}

REAL Arlequin::GlueDistance(const VecDouble &x, REAL *dddx){
    REAL dmin = 1.e300;
    REAL dir = 0.;
    for (const VecDouble &xb : fGlueBoundary){
        const REAL d = std::fabs(x[0] - xb[0]);
        if (d < dmin){
            dmin = d;
            dir = x[0] >= xb[0] ? 1. : -1.;
        }
    }
    if (dddx) *dddx = dir;
    return dmin;
}

int Arlequin::LocateLocal(const VecDouble &x, VecDouble *xi){
    for (int iel : VolumeElements(1)){
        const auto &box = fBox[1][iel];
        const REAL tol = kTol * std::max(1., box.second - box.first);
        if (x[0] < box.first - tol || x[0] > box.second + tol) continue;
        if (!xi) return iel;
        if (InverseMap(fMeshVector[1]->ElementVec()[iel], x, *xi)) return iel;
    }
    return -1;
}

REAL Arlequin::LocalWeightOfDistance(REAL d, REAL *dad){
    if (dad) *dad = 0.;
    const REAL l = fGlueZoneThickness;
    if (d > l * (1. + 1.e-8)) return 1. - fEpsilon;
    switch (fWeightType){
        case ArlequinWeightType::kConstant:
            return 0.5;
        case ArlequinWeightType::kLinear:
            if (dad) *dad = (1. - fEpsilon) / l;
            return (1. - fEpsilon) * std::min(d, l) / l;
    }
    return 0.5;
}

REAL Arlequin::LocalWeight(const VecDouble &x){
    if (LocateLocal(x) < 0) return 0.;
    return LocalWeightOfDistance(GlueDistance(x));
}

REAL Arlequin::GlobalWeight(const VecDouble &x){
    return 1. - LocalWeight(x);
}

VecDouble Arlequin::LocalWeightGradient(const VecDouble &x){
    VecDouble g = VecDouble::Zero(3);
    REAL dddx = 0., dad = 0.;
    const REAL d = GlueDistance(x, &dddx);
    LocalWeightOfDistance(d, &dad);
    g[0] = dad * dddx;
    return g;
}

//------------------------------------------------------------------------------
//------------------------------MULTIPLIER MESH---------------------------------
//------------------------------------------------------------------------------

void Arlequin::BuildMultiplierMesh(){
    CompMesh *local = fMeshVector[1];
    GeoMesh *localGeo = local->Reference();

    // gluing zone: local elements whose nodes are all in it
    fMultiplierToLocal.clear();
    for (int iel : VolumeElements(1)){
        GeoElement *gel = local->ElementVec()[iel]->Reference();
        bool inside = true;
        for (int i = 0; i < gel->NGeometricNodes() && inside; i++){
            const VecDouble &x = localGeo->NodeVec()[gel->getGeometricNodes()[i]]->getCoordinates();
            inside = GlueDistance(x) <= fGlueZoneThickness * (1. + 1.e-8) + kTol;
        }
        if (inside) fMultiplierToLocal.push_back(iel);
    }
    if (fMultiplierToLocal.empty()){
        std::cout << "Arlequin: no local element in the gluing zone (thickness smaller than the elements?)\n";
        PanicButton();
    }

    // geometric mesh of the gluing zone: copies of the local elements (same node order, so the
    // parametric coordinates of a multiplier element are those of its local element) with only
    // the nodes they use (an isoparametric mesh creates a connect per node)
    delete fMultiplierGeoMesh;
    fMultiplierGeoMesh = new GeoMesh();
    fMultiplierGeoMesh->SetDimension(local->Dimension());
    std::map<int,int> nodeMap;
    for (int iel : fMultiplierToLocal){
        GeoElement *gel = local->ElementVec()[iel]->Reference();
        for (int i = 0; i < gel->NGeometricNodes(); i++){
            const int node = gel->getGeometricNodes()[i];
            if (nodeMap.count(node)) continue;
            VecDouble x = localGeo->NodeVec()[node]->getCoordinates();
            const int index = static_cast<int>(fMultiplierGeoMesh->NodeVec().size());
            fMultiplierGeoMesh->NodeVec().push_back(new Node(x, index));
            nodeMap[node] = index;
        }
    }
    const int matid = 1;
    for (int iel : fMultiplierToLocal){
        GeoElement *gel = local->ElementVec()[iel]->Reference();
        VecInt nodes(gel->NGeometricNodes());
        for (int i = 0; i < nodes.size(); i++) nodes[i] = nodeMap[gel->getGeometricNodes()[i]];
        const int index = static_cast<int>(fMultiplierGeoMesh->ElementVec().size());
        int mat = matid;
        fMultiplierGeoMesh->ElementVec().push_back(CopyGeoElement(gel, index, nodes, fMultiplierGeoMesh, mat));
    }
    GmshTools::BuildNeighbourInformation(fMultiplierGeoMesh);

    // computational mesh of the multipliers: the space of the local mesh
    delete fMeshVector[2];
    CompMesh *mult = new CompMesh(fMultiplierGeoMesh, local->GetApproxType());
    mult->Dimension() = local->Dimension();
    mult->SetDefaultOrder(local->GetDefaultOrder());
    mult->InsertMaterial(new ArlequinMultiplier(matid, local->Dimension(), local->NState()));
    mult->AutoBuild();
    fMeshVector[2] = mult;
}

//------------------------------------------------------------------------------
//-------------------------------WEIGHT FUNCTIONS-------------------------------
//------------------------------------------------------------------------------

void Arlequin::SetWeightFunctions(){
    // Points where the weight functions are not smooth: the gluing boundary (d = 0) and the end of
    // the gluing zone (d = l). The elements that contain them in their interior are integrated by a
    // composite rule over their parts (the rule of the element in each part): otherwise the kink
    // (or jump) of the weights inside the elements spoils the rates of the elements of order >= 2
    std::vector<REAL> breaks;
    for (const VecDouble &xb : fGlueBoundary){
        breaks.push_back(xb[0]);
        breaks.push_back(xb[0] - fGlueZoneThickness);
        breaks.push_back(xb[0] + fGlueZoneThickness);
    }
    for (int imesh = 0; imesh < 2; imesh++){
        for (int iel : VolumeElements(imesh)){
            Element *el = fMeshVector[imesh]->ElementVec()[iel];
            const auto &box = fBox[imesh][iel];
            const REAL tol = 1.e-8 * (box.second - box.first);
            std::vector<REAL> cuts;
            for (REAL xc : breaks){
                if (xc <= box.first + tol || xc >= box.second - tol) continue;
                VecDouble x = VecDouble::Zero(3), xic(1);
                x[0] = xc;
                InverseMap(el, x, xic);
                cuts.push_back(xic[0]);
            }
            if (!cuts.empty()){
                cuts.push_back(-1.);
                cuts.push_back(1.);
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(std::unique(cuts.begin(), cuts.end(), [](REAL a, REAL b){ return std::fabs(a-b) < 1.e-12; }), cuts.end());
                const int nbase = el->getNumberOfIntegrationPoints();
                const int nparts = static_cast<int>(cuts.size()) - 1;
                MatrixDouble points(nbase*nparts, 1);
                VecDouble weights(nbase*nparts);
                for (int ip = 0; ip < nparts; ip++){
                    VecDouble s(nbase), w(nbase);
                    IntRule1d::gauleg(cuts[ip], cuts[ip+1], s, w);
                    points.block(ip*nbase, 0, nbase, 1) = s;
                    weights.segment(ip*nbase, nbase) = w;
                }
                el->SetIntegrationRule(points, weights);
            }

            IntPointData &data = el->IntegrationData();
            const int npts = el->getNumberOfIntegrationPoints();
            VecDouble xi(el->Dimension());
            for (int ip = 0; ip < npts; ip++){
                for (int k = 0; k < xi.size(); k++) xi[k] = el->IntegPointCoordinate(ip, k);
                data.fAdimCoord = xi;
                el->Reference()->ComputeJacobian(data);
                const VecDouble x = data.fX;
                const REAL alpha = imesh == 0 ? GlobalWeight(x) : LocalWeightOfDistance(GlueDistance(x));
                el->setIntegPointWeightFunction(ip, alpha);
            }
        }
    }
}

void Arlequin::ComputeIntersections(){
    // global elements whose interval overlaps (with a positive length) each multiplier element
    fIntersections.assign(fMultiplierToLocal.size(), {});
    const std::vector<int> globalEls = VolumeElements(0);
    for (size_t im = 0; im < fMultiplierToLocal.size(); im++){
        const auto &bm = fBox[1][fMultiplierToLocal[im]];
        const REAL tol = kTol * std::max(1., bm.second - bm.first);
        for (int iel : globalEls){
            const auto &bg = fBox[0][iel];
            const REAL a = std::max(bm.first, bg.first), b = std::min(bm.second, bg.second);
            if (b - a > tol) fIntersections[im].push_back(iel);
        }
        if (fIntersections[im].empty()){
            std::cout << "Arlequin: a gluing element is outside the global mesh\n";
            PanicButton();
        }
    }
}

//------------------------------------------------------------------------------
//-----------------------------------ASSEMBLY-----------------------------------
//------------------------------------------------------------------------------

void Arlequin::AssembleCoupling(MatrixType *mat, const int start[3], bool matrix, bool rhs){
    CompMesh *global = fMeshVector[0], *local = fMeshVector[1], *mult = fMeshVector[2];
    const int ns = mult->NState();

    // stabilization: residuals of the models of the Poisson problem (-Laplacian(u) = f)
    const bool stab = fStabilization != ArlequinStabilization::kNone;
    const bool gradStab = fStabilization == ArlequinStabilization::kResidualGradient;
    Poisson *poisson = dynamic_cast<Poisson *>(local->ElementVec()[fMultiplierToLocal[0]]->GetWeakForm());
    if (stab && (!poisson || ns != 1)){
        std::cout << "Arlequin: the stabilization is implemented for the Poisson problem only\n";
        PanicButton();
    }
    // weights of the residuals of the local (w1) and global (w0) models
    const REAL w1 = fStabResidual == ArlequinResidual::kGlobal ? 0. : (fStabResidual == ArlequinResidual::kBoth ? 0.5 : 1.);
    const REAL w0 = fStabResidual == ArlequinResidual::kLocal ? 0. : (fStabResidual == ArlequinResidual::kBoth ? 0.5 : 1.);
    // second derivatives of the multipliers by the elements (GLS with the H1 coupling)
    const bool needD2L = stab && !gradStab && fK1 != 0.;

    // derivative of alpha_1 at x (alpha_0' = -alpha_1'; piecewise linear weights)
    auto alphaPrime = [this](const VecDouble &x){
        REAL dddx = 0., dad = 0.;
        LocalWeightOfDistance(GlueDistance(x, &dddx), &dad);
        return dad * dddx;
    };

    std::vector<int> eqL, eq1, eq0;
    MatrixDouble UL, U1, U0, GL, G1, G0, DL, D1, D0;
    MatrixDouble B1, B0, S0, SLL, SL1;
    VecDouble FL, lapL;
    VecDouble xi(1), xi0(1);

    for (size_t im = 0; im < fMultiplierToLocal.size(); im++){
        Element *elL = mult->ElementVec()[im];
        Element *el1 = local->ElementVec()[fMultiplierToLocal[im]];
        GlobalEquations(elL, start[2], eqL);
        GlobalEquations(el1, start[1], eq1);
        Coefficients(elL, ns, UL);
        Coefficients(el1, ns, U1);
        const int nL = UL.cols(), n1 = U1.cols();
        const int pL = ElementOrder(elL, mult->GetDefaultOrder());
        const int p1 = ElementOrder(el1, local->GetDefaultOrder());

        // ---- coupling with the local model and stabilization (multiplier terms and residual of
        //      the local model), on the multiplier element
        B1.setZero(ns*nL, ns*n1);
        SLL.setZero(ns*nL, ns*nL);
        SL1.setZero(ns*nL, ns*n1);
        FL.setZero(ns*nL);
        const auto box = fBox[1][fMultiplierToLocal[im]];
        const REAL h = (box.second - box.first) / pL;
        // tau = c h^2 (GLS), c h^4 (gradient of the residual: |mu'| ~ |mu|/h, so both forms have the
        // same strength on the oscillating multipliers; with h^2 the gradient form would perturb the
        // gluing constraint by O(h^p) and lose one order)
        const REAL tau = gradStab ? fStabCoef * h * h * h * h : fStabCoef * h * h;
        {
            const int npts = std::max(pL, p1) + 3;
            VecDouble s(npts), w(npts);
            IntRule1d::gauleg(-1., 1., s, w);
            for (int ip = 0; ip < npts; ip++){
                xi[0] = s[ip];
                if (gradStab){
                    ShapeDerivatives1D(elL, s[ip], pL, DL);
                    if (w1 != 0.) ShapeDerivatives1D(el1, s[ip], p1, D1);
                }
                Evaluate(elL, xi, needD2L);
                Evaluate(el1, xi);
                const IntPointData &dL = elL->IntegrationData();
                const IntPointData &d1 = el1->IntegrationData();
                const REAL WJ = w[ip] * dL.fJacA0;
                GlobalGradients(elL, GL);
                GlobalGradients(el1, G1);
                for (int i = 0; i < nL; i++){
                    for (int j = 0; j < n1; j++){
                        const REAL c = WJ * (fK0 * dL.fPhi[i] * d1.fPhi[j] + fK1 * GL.col(i).dot(G1.col(j)));
                        for (int k = 0; k < ns; k++) B1(ns*i+k, ns*j+k) += c;
                    }
                }
                if (!stab) continue;

                const REAL ap = alphaPrime(dL.fX);
                const REAL c = tau * WJ;
                if (!gradStab){
                    // GLS: L(mu) (w1 r_1 + w0 r_0), r_m = L(lambda) + alpha_1' u_m'
                    if (fK1 != 0.) Laplacian(elL, lapL);
                    else lapL.setZero(nL);
                    for (int i = 0; i < nL; i++){
                        const REAL Li = fK0 * dL.fPhi[i] - fK1 * lapL[i];
                        for (int j = 0; j < nL; j++){
                            const REAL Lj = fK0 * dL.fPhi[j] - fK1 * lapL[j];
                            SLL(i,j) -= c * (w0 + w1) * Li * Lj;
                        }
                        for (int j = 0; j < n1; j++) SL1(i,j) -= c * w1 * Li * ap * G1(0,j);
                    }
                } else {
                    // gradient of the residual: mu' (w1 r_1' + w0 r_0'),
                    // r_m' = k0 lambda' - k1 lambda''' + alpha_1' u_m''
                    for (int i = 0; i < nL; i++){
                        const REAL Di = DL(1,i);
                        for (int j = 0; j < nL; j++){
                            SLL(i,j) -= c * (w0 + w1) * Di * (fK0 * DL(1,j) - fK1 * DL(3,j));
                        }
                        if (w1 != 0.){
                            for (int j = 0; j < n1; j++) SL1(i,j) -= c * w1 * Di * ap * D1(2,j);
                        }
                    }
                }
            }
        }

        // ---- coupling with the global model (and the residual of the global model in the
        //      stabilization), on the intersections with the global elements
        std::vector<std::tuple<int,MatrixDouble,MatrixDouble>> blocks0;
        for (int ig : fIntersections[im]){
            Element *el0 = global->ElementVec()[ig];
            const auto &bg = fBox[0][ig];
            const REAL a = std::max(box.first, bg.first), b = std::min(box.second, bg.second);
            // the intersection in the parametric coordinate of the multiplier element
            VecDouble xa = VecDouble::Zero(3), xb = VecDouble::Zero(3), xia(1), xib(1);
            xa[0] = a;
            xb[0] = b;
            InverseMap(elL, xa, xia);
            InverseMap(elL, xb, xib);
            Coefficients(el0, ns, U0);
            const int n0 = U0.cols();
            const int p0 = ElementOrder(el0, global->GetDefaultOrder());
            B0.setZero(ns*nL, ns*n0);
            S0.setZero(ns*nL, ns*n0);
            const bool stab0 = stab && w0 != 0.;

            const int npts = std::max(pL, p0) + 3;
            VecDouble s(npts), w(npts);
            IntRule1d::gauleg(std::min(xia[0], xib[0]), std::max(xia[0], xib[0]), s, w);
            for (int ip = 0; ip < npts; ip++){
                xi[0] = s[ip];
                Evaluate(elL, xi, stab0 && needD2L);
                const IntPointData &dL = elL->IntegrationData();
                const REAL WJ = w[ip] * dL.fJacA0;
                const VecDouble x = dL.fX;
                InverseMap(el0, x, xi0);
                if (stab0 && gradStab) ShapeDerivatives1D(el0, xi0[0], p0, D0);
                Evaluate(el0, xi0);
                const IntPointData &d0 = el0->IntegrationData();
                GlobalGradients(elL, GL);
                GlobalGradients(el0, G0);
                for (int i = 0; i < nL; i++){
                    for (int j = 0; j < n0; j++){
                        const REAL c = WJ * (fK0 * dL.fPhi[i] * d0.fPhi[j] + fK1 * GL.col(i).dot(G0.col(j)));
                        for (int k = 0; k < ns; k++) B0(ns*i+k, ns*j+k) += c;
                    }
                }
                if (!stab0) continue;

                // u_0 part of w0 r_0 (GLS: alpha_1' u_0'; gradient: alpha_1' u_0'')
                const REAL c = tau * WJ * w0 * alphaPrime(x);
                if (!gradStab){
                    if (fK1 != 0.) Laplacian(elL, lapL);
                    else lapL.setZero(nL);
                    for (int i = 0; i < nL; i++){
                        const REAL Li = fK0 * dL.fPhi[i] - fK1 * lapL[i];
                        for (int j = 0; j < n0; j++) S0(i,j) -= c * Li * G0(0,j);
                    }
                } else {
                    for (int i = 0; i < nL; i++){
                        for (int j = 0; j < n0; j++) S0(i,j) -= c * GL(0,i) * D0(2,j);
                    }
                }
            }
            blocks0.emplace_back(ig, B0, S0);
        }

        // ---- global system: rows u_0 (+B0^T lambda), u_1 (-B1^T lambda),
        //      lambda ((B0 + S_L0) u_0 + (S_L1 - B1) u_1 + S_LL lambda = -F_L, written as residual)
        const VecDouble lambda = Eigen::Map<const VecDouble>(UL.data(), UL.size());
        const VecDouble u1 = Eigen::Map<const VecDouble>(U1.data(), U1.size());
        VecDouble RL = FL - SLL * lambda - SL1 * u1 + B1 * u1;
        if (matrix){
            const MatrixDouble KL1 = SL1 - B1;
            for (int i = 0; i < ns*nL; i++){
                for (int j = 0; j < ns*n1; j++){
                    REAL v = KL1(i,j), vt = -B1(i,j);
                    if (v != 0.) mat->AddValueMatrix(eqL[i], eq1[j], v);
                    if (vt != 0.) mat->AddValueMatrix(eq1[j], eqL[i], vt);
                }
                for (int j = 0; j < ns*nL; j++){
                    REAL v = SLL(i,j);
                    if (v != 0.) mat->AddValueMatrix(eqL[i], eqL[j], v);
                }
            }
        }
        if (rhs){
            const VecDouble R1 = B1.transpose() * lambda;
            for (int j = 0; j < ns*n1; j++){
                REAL v = R1[j];
                mat->AddValueRhs(eq1[j], v);
            }
        }
        for (auto &[ig, B, S] : blocks0){
            Element *el0 = global->ElementVec()[ig];
            GlobalEquations(el0, start[0], eq0);
            Coefficients(el0, ns, U0);
            const VecDouble u0 = Eigen::Map<const VecDouble>(U0.data(), U0.size());
            const MatrixDouble KL0 = B + S;
            RL -= KL0 * u0;
            if (matrix){
                for (int i = 0; i < B.rows(); i++){
                    for (int j = 0; j < B.cols(); j++){
                        REAL v = KL0(i,j), vt = B(i,j);
                        if (v != 0.) mat->AddValueMatrix(eqL[i], eq0[j], v);
                        if (vt != 0.) mat->AddValueMatrix(eq0[j], eqL[i], vt);
                    }
                }
            }
            if (rhs){
                const VecDouble R0 = -B.transpose() * lambda;
                for (int j = 0; j < B.cols(); j++){
                    REAL v = R0[j];
                    mat->AddValueRhs(eq0[j], v);
                }
            }
        }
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
    VecDouble uex(3);
    MatrixDouble duex(3,3);
    MatrixDouble U, G;
    VecDouble xi(1);

    // integrates over [xia, xib] of the parametric coordinate of el the squared errors of el
    auto integrate = [&](Element *el, REAL xia, REAL xib, REAL &eL2, REAL &eH1){
        Coefficients(el, 1, U);
        const int npts = 12;
        VecDouble s(npts), w(npts);
        IntRule1d::gauleg(xia, xib, s, w);
        for (int ip = 0; ip < npts; ip++){
            xi[0] = s[ip];
            Evaluate(el, xi);
            const IntPointData &d = el->IntegrationData();
            const REAL WJ = w[ip] * d.fJacA0;
            GlobalGradients(el, G);
            uex.setZero();
            duex.setZero();
            exact(d.fX, uex, duex);
            const REAL u = U.row(0).dot(d.fPhi);
            const REAL du = U.row(0).dot(G.row(0));
            eL2 += (u - uex[0]) * (u - uex[0]) * WJ;
            eH1 += (du - duex(0,0)) * (du - duex(0,0)) * WJ;
        }
    };

    // local model domain (union of the local element intervals)
    std::vector<std::pair<REAL,REAL>> localIntervals;
    for (int iel : VolumeElements(1)) localIntervals.push_back(fBox[1][iel]);

    // u_0 on the parts of its elements outside the local model (1D: the element interval minus
    // the local intervals)
    for (int iel : VolumeElements(0)){
        Element *el = fMeshVector[0]->ElementVec()[iel];
        std::vector<std::pair<REAL,REAL>> parts = {fBox[0][iel]};
        for (const auto &li : localIntervals){
            std::vector<std::pair<REAL,REAL>> next;
            for (const auto &p : parts){
                if (li.second <= p.first || li.first >= p.second){ next.push_back(p); continue; }
                if (li.first > p.first) next.push_back({p.first, li.first});
                if (li.second < p.second) next.push_back({li.second, p.second});
            }
            parts = next;
        }
        for (const auto &p : parts){
            if (p.second - p.first < kTol) continue;
            VecDouble xa = VecDouble::Zero(3), xb = VecDouble::Zero(3), xia(1), xib(1);
            xa[0] = p.first;
            xb[0] = p.second;
            InverseMap(el, xa, xia);
            InverseMap(el, xb, xib);
            integrate(el, std::min(xia[0], xib[0]), std::max(xia[0], xib[0]), err[2], err[3]);
        }
    }
    // u_1 in the local model
    for (int iel : VolumeElements(1)){
        integrate(fMeshVector[1]->ElementVec()[iel], -1., 1., err[4], err[5]);
    }
    // gap u_0 - u_1 in the gluing zone
    MatrixDouble U0, U1;
    for (size_t im = 0; im < fMultiplierToLocal.size(); im++){
        Element *el1 = fMeshVector[1]->ElementVec()[fMultiplierToLocal[im]];
        Coefficients(el1, 1, U1);
        const int npts = 12;
        VecDouble s(npts), w(npts);
        IntRule1d::gauleg(-1., 1., s, w);
        for (int ip = 0; ip < npts; ip++){
            xi[0] = s[ip];
            Evaluate(el1, xi);
            const REAL WJ = w[ip] * el1->IntegrationData().fJacA0;
            const VecDouble x = el1->IntegrationData().fX;
            const REAL u1 = U1.row(0).dot(el1->IntegrationData().fPhi);
            for (int ig : fIntersections[im]){
                Element *el0 = fMeshVector[0]->ElementVec()[ig];
                VecDouble xi0(1);
                if (!InverseMap(el0, x, xi0)) continue;
                Coefficients(el0, 1, U0);
                Evaluate(el0, xi0);
                const REAL u0 = U0.row(0).dot(el0->IntegrationData().fPhi);
                err[6] += (u0 - u1) * (u0 - u1) * WJ;
                break;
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
    VecDouble xi(1);
    for (Element *el : fMeshVector[2]->ElementVec()){
        if (!el) continue;
        Coefficients(el, 1, UL);
        const int npts = 12;
        VecDouble s(npts), w(npts);
        IntRule1d::gauleg(-1., 1., s, w);
        for (int ip = 0; ip < npts; ip++){
            xi[0] = s[ip];
            Evaluate(el, xi);
            const IntPointData &d = el->IntegrationData();
            const REAL e = UL.row(0).dot(d.fPhi) - lambdaExact(d.fX);
            err += e * e * w[ip] * d.fJacA0;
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
            scalnames = {"Multiplier"};
            vecnames = {"MultiplierDerivative"};
            if (lambdaExact) scalnames.insert(scalnames.end(), {"ExactMultiplier", "MultiplierError"});
        } else {
            // the volume weak forms must be Poisson (the names of the variables)
            for (auto &mat : cmesh->MaterialVector()){
                if (!mat.second || mat.second->Dimension() != cmesh->Dimension()) continue;
                if (!dynamic_cast<Poisson *>(mat.second)) printable = false;
            }
            scalnames = {"Solution"};
            vecnames = {"Derivative"};
            if (exact){
                scalnames.push_back("ExactSolution");
                vecnames.push_back("ExactDerivative");
            }
        }
        if (!printable){
            std::cout << "Arlequin::PrintResults: .vtu output implemented for Poisson weak forms only\n";
            continue;
        }
        VTUGenerator::PrintResults(cmesh, prefix + names[imesh], scalnames, vecnames);
    }

    // sampled values of the three models
    std::ofstream out(prefix + ".dat");
    out << std::scientific << std::setprecision(10);
    const char *titles[3] = {"global model u_0", "local model u_1", "Lagrange multiplier lambda"};
    MatrixDouble U, G;
    VecDouble xi(1), u(3);
    MatrixDouble du(3,3);
    for (int imesh = 0; imesh < 3; imesh++){
        CompMesh *cmesh = fMeshVector[imesh];
        if (imesh > 0) out << "\n\n";
        out << "# " << titles[imesh] << "\n# x value derivative weight exact exact_derivative\n";
        for (Element *el : cmesh->ElementVec()){
            if (!el || el->Dimension() != cmesh->Dimension()) continue;
            Coefficients(el, cmesh->NState(), U);
            for (int ip = 0; ip <= npts; ip++){
                xi[0] = -1. + 2. * ip / npts;
                Evaluate(el, xi);
                GlobalGradients(el, G);
                const IntPointData &d = el->IntegrationData();
                const REAL value = U.row(0).dot(d.fPhi);
                const REAL deriv = U.row(0).dot(G.row(0));
                const REAL weight = imesh == 0 ? GlobalWeight(d.fX) : LocalWeightOfDistance(GlueDistance(d.fX));
                REAL ex = 0., dex = 0.;
                if (imesh < 2 && exact){
                    u.setZero();
                    du.setZero();
                    exact(d.fX, u, du);
                    ex = u[0];
                    dex = du(0,0);
                } else if (imesh == 2 && lambdaExact){
                    ex = lambdaExact(d.fX);
                }
                out << d.fX[0] << " " << value << " " << deriv << " " << weight << " " << ex << " " << dex << "\n";
            }
            out << "\n";
        }
    }
}
