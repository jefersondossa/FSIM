#include "MEFGGlobalLocalTools.h"
#include <limits>
#include <cmath>
#include "GeoMesh.h"
#include "CompMesh.h"
#include "Elasticity2D.h"
#include "L2Projection.h"
#include "CompMeshTools.h"
#include "ElementEnriched.h"
#include "ElementMixed.h"
#include <algorithm>
#include <vector>

namespace {

// Bounding box of each candidate element of cmesh (elements for which
// isCandidateElement returns true), stored as bbox[2*dim*e + 2*k] = min_k,
// bbox[2*dim*e + 2*k + 1] = max_k, with dim the mesh dimension. The box is
// enlarged by 5% of its largest side, which covers the tolerance accepted by
// searchNodeCorrespondence (parametric coordinates up to 1% outside the element)
// and curved (quadratic) edges. For lower-dimensional elements (e.g. lines in a
// 2D mesh) the box of a straight element is flat in one direction; the margin of
// 5% of its length still contains every point lying on the element.
template <class Filter>
void BuildSearchBoxes(CompMesh *cmesh, Filter isCandidateElement,
                      std::vector<char> &isCandidate, std::vector<REAL> &bbox){

    const int dim = cmesh->Dimension();
    const int nel = cmesh->NElements();
    isCandidate.assign(nel, 0);
    bbox.assign(2*dim*nel, 0.);

    for (int e = 0; e < nel; e++){
        Element *el = cmesh->ElementVec()[e];
        if (!el || !el->Reference()) continue;
        if (!isCandidateElement(el)) continue;
        isCandidate[e] = 1;

        REAL *box = &bbox[2*dim*e];
        for (int k = 0; k < dim; k++){
            box[2*k]   =  std::numeric_limits<REAL>::max();
            box[2*k+1] = -std::numeric_limits<REAL>::max();
        }
        VecInt &geoNodes = el->Reference()->getGeometricNodes();
        for (int a = 0; a < geoNodes.size(); a++){
            Node *node = cmesh->Reference()->NodeVec()[geoNodes[a]];
            for (int k = 0; k < dim; k++){
                const REAL xk = node->getCoordinateValue(k);
                box[2*k]   = std::min(box[2*k], xk);
                box[2*k+1] = std::max(box[2*k+1], xk);
            }
        }
        REAL size = 0.;
        for (int k = 0; k < dim; k++) size = std::max(size, box[2*k+1] - box[2*k]);
        const REAL tol = 0.05*size;
        for (int k = 0; k < dim; k++){
            box[2*k]   -= tol;
            box[2*k+1] += tol;
        }
    }
}

inline bool InsideBox(const std::vector<REAL> &bbox, int e, int dim, const VecDouble &x){
    const REAL *box = &bbox[2*dim*e];
    for (int k = 0; k < dim; k++){
        if (x[k] < box[2*k] || x[k] > box[2*k+1]) return false;
    }
    return true;
}

} // namespace

void MEFGGlobalLocalTools::LocalToGlobalCorrespondence(CompMesh *cmeshG, CompMesh *cmeshL, 
                                                       std::map<int,int> &globalElementCorrespondence, 
                                                       std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                                       int overlappingRegion, int overlappingNHDirichletBoundary){
    
    Element *localElement = nullptr;
    Element *globalElement = nullptr;
    int dimension = cmeshG->Dimension();

    VecDouble x(dimension);
    VecDouble xsiCorr(2);

    MatrixDouble globalNode;
    int elCorr;

    // Candidate global elements (overlapping region, domain dimension) and their
    // bounding boxes, enlarged by a tolerance. The Newton search of
    // CompMeshTools::searchNodeCorrespondence is only run in elements whose box
    // contains the point, instead of in every element of the mesh.
    std::vector<char> isCandidate;
    std::vector<REAL> bbox;
    const int dimG = cmeshG->Dimension();
    BuildSearchBoxes(cmeshG,
                     [&](Element *el){ return el->Reference()->Material() == overlappingRegion &&
                                              el->Dimension() == dimG; },
                     isCandidate, bbox);

    for (int i=0; i<cmeshL->NElements(); i++){
        if(cmeshL->ElementVec()[i]->Dimension() == cmeshL->Dimension() || cmeshL->ElementVec()[i]->Reference()->Material() == overlappingNHDirichletBoundary){
            localElement = cmeshL->ElementVec()[i];

            int numberOfIntegrationPoints = localElement -> getNumberOfIntegrationPoints();
            localElement -> ComputeIntegPointCoordinates();

            globalNode.resize(numberOfIntegrationPoints, 2);
            globalNode.setZero();

            elCorr = 0;

            for(int index = 0; index < numberOfIntegrationPoints; index++){
                x.setZero();
                xsiCorr.fill(1e50);

                for(int k = 0; k < dimension; k++) x[k] = localElement->getIntegPointCoordinatesValue(index)[k];

                for (elCorr; elCorr<cmeshG->NElements(); elCorr++){
                    if (!isCandidate[elCorr]) continue;
                    if (!InsideBox(bbox, elCorr, dimension, x)) continue;
                    globalElement = cmeshG->ElementVec()[elCorr];

                    if(CompMeshTools ::searchNodeCorrespondence(x, cmeshG, elCorr, xsiCorr, globalElement)){
                        globalNode(index, 0) = xsiCorr[0]; globalNode(index, 1) = xsiCorr[1];
                        break;
                    }else{
                        elCorr = globalElement->Index();
                    }                 
                }        
            }

            globalNodeCorrespondence[localElement->Index()] = globalNode;
            globalElementCorrespondence[localElement->Index()] = elCorr;
        }
    }


}

void MEFGGlobalLocalTools::LocalToGlobalCorrespondenceBoundary(CompMesh *cmeshG, CompMesh *cmeshL,
                                                           std::map<int,int> &globalElementCorrespondence,
                                                           std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                                           int overlappingNHNeumannBoundary){

    Element *localElement = nullptr;
    Element *globalElement = nullptr;
    int dimension = cmeshG->Dimension();

    VecDouble x(dimension);
    VecDouble xsiCorr(1);

    MatrixDouble globalNode;
    int elCorr;

    // Candidate global elements (lower-dimensional ones, as in the search below)
    // and their bounding boxes: the Newton search only runs where the point can be.
    std::vector<char> isCandidate;
    std::vector<REAL> bbox;
    const int dimG = cmeshG->Dimension();
    BuildSearchBoxes(cmeshG, [&](Element *el){ return el->Dimension() != dimG; },
                     isCandidate, bbox);

    for (int i=0; i<cmeshL->NElements(); i++){
        localElement = cmeshL->ElementVec()[i];
        if (!localElement) continue;
        if(cmeshL->ElementVec()[i]->Dimension() == cmeshL->Dimension()) continue;
        if (localElement->Reference()->Material() != overlappingNHNeumannBoundary) continue;

        int numberOfIntegrationPoints = localElement -> getNumberOfIntegrationPoints();
        localElement -> ComputeIntegPointCoordinates();

        globalNode.resize(numberOfIntegrationPoints, 2);
        globalNode.setZero();

        elCorr = 0;

        for(int index = 0; index < numberOfIntegrationPoints; index++){
            x.setZero();
            xsiCorr.setZero();

            for(int k = 0; k < dimension; k++) x[k] = localElement->getIntegPointCoordinatesValue(index)[k];

            for (elCorr; elCorr<cmeshG->NElements(); elCorr++){
                if (!isCandidate[elCorr]) continue;
                if (!InsideBox(bbox, elCorr, dimension, x)) continue;
                globalElement = cmeshG->ElementVec()[elCorr];

                if(CompMeshTools ::searchNodeCorrespondence(x, cmeshG, elCorr, xsiCorr, globalElement)){
                    globalElement->IntegrationData().fA0.resize(1,1);
                    globalElement->IntegrationData().fA0Inv.resize(1,1);
                    globalNode(index, 0) = xsiCorr[0];
                    break;
                }else{
                    globalElement->IntegrationData().fA0.resize(1,1);
                    globalElement->IntegrationData().fA0Inv.resize(1,1);
                    elCorr = globalElement->Index();
                }        
            }        
        }

        globalNodeCorrespondence[localElement->Index()] = globalNode;
        globalElementCorrespondence[localElement->Index()] = elCorr;
    }
};


void MEFGGlobalLocalTools::CreateEnrichedModel(CompMesh *cmeshG, CompMesh *cmeshL, 
                                               std::map<int,int> &globalElementCorrespondence, 
                                               std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                               std::map<int,int> &enrichedConnects,
                                               int overlappingNHNeumannBoundary,
                                               GlobalLocalEnrichment *globalLocal){

    int dimension = cmeshG->Dimension();

    // Create the new connects in the global mesh for the enriched nodes and resize the connect vector of the global mesh accordingly. 
    // The number of new connects is equal to the number of enriched nodes, since we are considering only one degree of freedom per node, 
    // but it can be easily generalized for more degrees of freedom per node.
    int nConnects = cmeshG->NConnects();
    int nEnrichedConnects = enrichedConnects.size();
    cmeshG->ConnectVec().resize(nConnects + nEnrichedConnects);
    int count = 0;
    int SeqNum = cmeshG->NGlobalDOF();
    int nstate = cmeshG->NState();
    for(auto &con:enrichedConnects){;
        Connect* originalConnect = cmeshG->ConnectVec()[con.first];
        int nshape = originalConnect->GetNShapeFunctions();
        int order = originalConnect->GetOrder();
        Connect* c = new Connect(dimension, nshape, order, nConnects+count, SeqNum);
        SeqNum += nstate;
        con.second = nConnects+count;
        cmeshG->ConnectVec()[nConnects+count] = c;
        count++;
    }

    //cmeshG->Print("cmeshGEnriched.txt");

    //Count the number local elements to enrich in the global mesh
    int nelsToEnrich = 0;
    for (auto el:cmeshL->ElementVec()){
        if (el->Dimension() != cmeshL->Dimension() && el->Reference()->Material() != overlappingNHNeumannBoundary) continue;
        nelsToEnrich++;
    }
    int nElementsG = cmeshG->NElements();
    cmeshG->ElementVec().resize(cmeshG->NElements() + nelsToEnrich);
    //Create the enriched elements in the global mesh
    count = 0;
    for (auto localEl:cmeshL->ElementVec()){
        if (localEl->Dimension() != cmeshL->Dimension() && localEl->Reference()->Material() != overlappingNHNeumannBoundary) continue;
        Element* globalEl = cmeshG->ElementVec()[globalElementCorrespondence[localEl->Index()]];
        ElementEnriched *enrichedEl = new ElementEnriched(nElementsG+count, localEl, globalEl, cmeshG, globalLocal);
        enrichedEl->setCorrespondence(&globalElementCorrespondence, &globalNodeCorrespondence);
        
        //Sets which node will have enriched solution
        enrichedEl->SetEnrichmentData(&enrichedConnects);

        //Remove global element weak form, for skipping it when contributing in the global stiffness matrix and rhs.
        if (globalEl->Dimension() == cmeshG->Dimension()){
            globalEl->SetWeakForm(nullptr);
        }

        //Seek how many connects will be enriched in the global element and construct the proper connectivity for the enriched element.
        auto elConnects = globalEl->getConnectivity();
        VecInt enrichedCon = globalEl->getConnectivityIndices();
        for (int i = 0; i < elConnects.size(); i++){
            if (enrichedConnects.find(elConnects[i]->Index()) != enrichedConnects.end()){
                enrichedCon.conservativeResize(enrichedCon.size() + 1); // Increase size by 1
                enrichedCon(enrichedCon.size() - 1) = enrichedConnects[elConnects[i]->Index()];          
            }
        }
        enrichedEl->getConnectivity().resize(enrichedCon.size());
        enrichedEl->setConnectivity(enrichedCon);
        cmeshG->ElementVec()[nElementsG+count] = enrichedEl;
        count++;
    }
    // Update the problem size
    int fNGlobalDOF  = 0;
    for (int i = 0; i < cmeshG->NConnects(); i++){
        int nstate = cmeshG->NState();
        fNGlobalDOF += cmeshG->ConnectVec()[i]->GetNShapeFunctions() * nstate;
    }
    cmeshG->NGlobalDOF() = fNGlobalDOF;
    

};

void MEFGGlobalLocalTools::CreateMixedEnrichedModel(
    CompMesh *cmeshG,
    CompMesh *cmeshL,
    std::map<int,int> &globalElementCorrespondence,
    std::map<int, MatrixDouble> &globalNodeCorrespondence,
    std::map<int,int> &enrichedConnects,
    int overlappingNHNeumannBoundary,
    MixedGlobalLocalEnrichment *globalLocal)
{
    if (!cmeshG || !cmeshL || !globalLocal) {
        PanicButton();
        return;
    }

    MixedCompMesh *mixedCmeshG = dynamic_cast<MixedCompMesh *>(cmeshG);
    MixedCompMesh *mixedCmeshL = dynamic_cast<MixedCompMesh *>(cmeshL);

    if (!mixedCmeshG || !mixedCmeshL) {
        PanicButton();
        return;
    }

    if (mixedCmeshG->MeshVector().empty()) {
        PanicButton();
        return;
    }

    CompMesh *dispMeshG = mixedCmeshG->MeshVector()[0];

    if (!dispMeshG) {
        PanicButton();
        return;
    }

    // ------------------------------------------------------------
    // 1. Create enriched connects in the displacement mesh
    // ------------------------------------------------------------

    const int nConnects = dispMeshG->NConnects();
    const int nEnrichedConnects =
        static_cast<int>(enrichedConnects.size());

    dispMeshG->ConnectVec().resize(nConnects + nEnrichedConnects);

    int seqNum = cmeshG->NGlobalDOF();
    int count = 0;

    for (auto &con : enrichedConnects) {

        const int originalConnectIndex = con.first;

        if (originalConnectIndex < 0 || originalConnectIndex >= nConnects) {
            PanicButton();
            return;
        }

        Connect *originalConnect =
            dispMeshG->ConnectVec()[originalConnectIndex];

        if (!originalConnect) {
            PanicButton();
            return;
        }

        const int nshape = originalConnect->GetNShapeFunctions();
        const int order  = originalConnect->GetOrder();
        const int nstate = originalConnect->GetNStateVariables();

        const int newConnectIndex = nConnects + count;

        Connect *newConnect =
            new Connect(nstate, nshape, order, newConnectIndex, seqNum);

        seqNum += nshape * nstate;

        con.second = newConnectIndex;
        dispMeshG->ConnectVec()[newConnectIndex] = newConnect;

        count++;
    }

    // ------------------------------------------------------------
    // 2. Count local elements to enrich
    // ------------------------------------------------------------

    int nelsToEnrich = 0;

    for (auto localEl : cmeshL->ElementVec()) {

        if (!localEl) continue;
        if (!localEl->Reference()) continue;

        const bool isDomainElement =
            localEl->Dimension() == cmeshL->Dimension();

        const bool isNeumannBoundary =
            localEl->Reference()->Material() == overlappingNHNeumannBoundary;

        if (!isDomainElement && !isNeumannBoundary) continue;

        nelsToEnrich++;
    }

    const int nElementsDispG  = dispMeshG->NElements();
    const int nElementsMixedG = cmeshG->NElements();

    dispMeshG->ElementVec().resize(nElementsDispG + nelsToEnrich);
    cmeshG->ElementVec().resize(nElementsMixedG + nelsToEnrich);

    // ------------------------------------------------------------
    // 3. Create enriched elements
    // ------------------------------------------------------------

    count = 0;

    for (auto localEl : cmeshL->ElementVec()) {

        if (!localEl) continue;
        if (!localEl->Reference()) continue;

        const bool isDomainElement =
            localEl->Dimension() == cmeshL->Dimension();

        const bool isNeumannBoundary =
            localEl->Reference()->Material() == overlappingNHNeumannBoundary;

        if (!isDomainElement && !isNeumannBoundary) continue;

        auto itCorrespondence =
            globalElementCorrespondence.find(localEl->Index());

        if (itCorrespondence == globalElementCorrespondence.end()) {
            PanicButton();
            return;
        }

        const int globalElIndex = itCorrespondence->second;

        if (globalElIndex < 0 ||
            globalElIndex >= static_cast<int>(cmeshG->ElementVec().size()))
        {
            PanicButton();
            return;
        }

        Element *globalEl = cmeshG->ElementVec()[globalElIndex];

        if (!globalEl) {
            PanicButton();
            return;
        }

        ElementMixed *globalElMixed =
            dynamic_cast<ElementMixed *>(globalEl);

        if (!globalElMixed) {
            PanicButton();
            return;
        }

        if (globalElMixed->SubElements().size() < 2 ||
            !globalElMixed->SubElements()[0] ||
            !globalElMixed->SubElements()[1])
        {
            PanicButton();
            return;
        }

        const int newDispElementIndex  = nElementsDispG  + count;
        const int newMixedElementIndex = nElementsMixedG + count;

        ElementEnriched *enrichedEl =
            new ElementEnriched(
                newMixedElementIndex,
                localEl,
                globalEl,
                mixedCmeshG,
                globalLocal
            );

        enrichedEl->setCorrespondence(
            &globalElementCorrespondence,
            &globalNodeCorrespondence
        );

        enrichedEl->SetEnrichmentData(&enrichedConnects);

        // --------------------------------------------------------
        // Remove original global element weak form
        // --------------------------------------------------------

        if (globalEl->Dimension() == dispMeshG->Dimension()) {

            if (globalElIndex >= 0 &&
                globalElIndex < static_cast<int>(dispMeshG->ElementVec().size()) &&
                dispMeshG->ElementVec()[globalElIndex])
            {
                dispMeshG->ElementVec()[globalElIndex]->SetWeakForm(nullptr);
            }

            globalEl->SetWeakForm(nullptr);
        }

        // --------------------------------------------------------
        // Connectivity order:
        //
        // [standard displacement connects]
        // [enriched displacement connects]
        // [pressure connects]
        // --------------------------------------------------------

        std::vector<Connect *> enrichedConnectivity =
            globalElMixed->SubElements()[0]->getConnectivity();

        auto globalDispConnects =
            globalElMixed->SubElements()[0]->getConnectivity();

        for (auto connect : globalDispConnects) {

            if (!connect) continue;

            auto itEnriched =
                enrichedConnects.find(connect->Index());

            if (itEnriched == enrichedConnects.end()) continue;

            const int enrichedConnectIndex = itEnriched->second;

            if (enrichedConnectIndex < 0 ||
                enrichedConnectIndex >=
                    static_cast<int>(dispMeshG->ConnectVec().size()))
            {
                PanicButton();
                return;
            }

            Connect *enrichedConnect =
                dispMeshG->ConnectVec()[enrichedConnectIndex];

            if (!enrichedConnect) {
                PanicButton();
                return;
            }

            enrichedConnectivity.push_back(enrichedConnect);
        }

        std::vector<Connect *> pressureConnectivity =
            globalElMixed->SubElements()[1]->getConnectivity();

        enrichedConnectivity.insert(
            enrichedConnectivity.end(),
            pressureConnectivity.begin(),
            pressureConnectivity.end()
        );

        enrichedEl->setConnectivity(enrichedConnectivity);

        if (newDispElementIndex < 0 ||
            newDispElementIndex >=
                static_cast<int>(dispMeshG->ElementVec().size()))
        {
            PanicButton();
            return;
        }

        if (newMixedElementIndex < 0 ||
            newMixedElementIndex >=
                static_cast<int>(cmeshG->ElementVec().size()))
        {
            PanicButton();
            return;
        }

        dispMeshG->ElementVec()[newDispElementIndex] = enrichedEl;
        cmeshG->ElementVec()[newMixedElementIndex] = enrichedEl;

        count++;
    }

    // ------------------------------------------------------------
    // 4. Update total number of global DOFs
    // ------------------------------------------------------------

    int nGlobalDOF = 0;

    for (int imesh = 0;
         imesh < static_cast<int>(mixedCmeshG->MeshVector().size());
         imesh++)
    {
        CompMesh *mesh = mixedCmeshG->MeshVector()[imesh];

        if (!mesh) continue;

        for (int ic = 0; ic < mesh->NConnects(); ic++) {

            Connect *con = mesh->ConnectVec()[ic];

            if (!con) {
                PanicButton();
                return;
            }

            const int nshape = con->GetNShapeFunctions();
            const int nstate = con->GetNStateVariables();

            nGlobalDOF += nshape * nstate;
        }
    }

    cmeshG->NGlobalDOF() = nGlobalDOF;
}

int MEFGGlobalLocalTools::SelectEnrichedConnects(CompMesh *dispMeshG, int overlappingRegion,
                                                 const std::set<int> &dirichletMaterials,
                                                 const VecDouble &singularPoint, int nLayers,
                                                 std::map<int,int> &enrichedConnects){

    const int dim = dispMeshG->Dimension();
    GeoMesh *gmesh = dispMeshG->Reference();

    std::vector<Element*> overlapEls;
    std::set<int> forbidden;          // connects that can never be enriched

    for (auto el : dispMeshG->ElementVec()){
        if (!el || !el->Reference()) continue;
        const int mat = el->Reference()->Material();
        auto connects = el->getConnectivity();

        if (dirichletMaterials.count(mat)){
            for (auto c : connects) forbidden.insert(c->Index());
            continue;
        }
        if (el->Dimension() != dim) continue;

        if (mat == overlappingRegion){
            overlapEls.push_back(el);
        } else {
            // Connects shared with elements outside the local domain
            for (auto c : connects) forbidden.insert(c->Index());
        }
    }

    if (overlapEls.empty()){
        std::cout << "SelectEnrichedConnects: no element with material " << overlappingRegion << std::endl;
        PanicButton();
        return 0;
    }

    std::vector<Element*> selected;

    if (nLayers <= 0){
        selected = overlapEls;
    } else {
        // Connect of the geometric node closest to the singular point. For
        // isoparametric elements connect i corresponds to geometric node i.
        int singularConnect = -1;
        REAL minDist = std::numeric_limits<REAL>::max();
        for (auto el : overlapEls){
            VecInt &geoNodes = el->Reference()->getGeometricNodes();
            auto connects = el->getConnectivity();
            if (static_cast<int>(connects.size()) != geoNodes.size()){
                std::cout << "SelectEnrichedConnects: only isoparametric elements are supported" << std::endl;
                PanicButton();
                return 0;
            }
            for (int i = 0; i < geoNodes.size(); i++){
                REAL dist = 0.;
                for (int k = 0; k < singularPoint.size(); k++){
                    REAL d = gmesh->NodeVec()[geoNodes[i]]->getCoordinateValue(k) - singularPoint[k];
                    dist += d*d;
                }
                if (dist < minDist){
                    minDist = dist;
                    singularConnect = connects[i]->Index();
                }
            }
        }

        // Layer by layer: an element joins the set when it shares a connect with
        // the connects already reached
        std::set<int> reached = {singularConnect};
        std::vector<bool> isSelected(overlapEls.size(), false);
        for (int layer = 0; layer < nLayers; layer++){
            std::set<int> newReached = reached;
            for (size_t e = 0; e < overlapEls.size(); e++){
                if (isSelected[e]) continue;
                auto connects = overlapEls[e]->getConnectivity();
                bool touches = false;
                for (auto c : connects) if (reached.count(c->Index())) {touches = true; break;}
                if (!touches) continue;
                isSelected[e] = true;
                for (auto c : connects) newReached.insert(c->Index());
            }
            reached = newReached;
        }
        for (size_t e = 0; e < overlapEls.size(); e++) if (isSelected[e]) selected.push_back(overlapEls[e]);
    }

    int count = 0;
    for (auto el : selected){
        for (auto c : el->getConnectivity()){
            if (forbidden.count(c->Index())) continue;
            if (enrichedConnects.count(c->Index())) continue;
            enrichedConnects[c->Index()] = -1;
            count++;
        }
    }
    return count;
}

int MEFGGlobalLocalTools::SelectEnrichedConnectsBuffer(CompMesh *dispMeshG, int overlappingRegion,
                                                       const std::set<int> &dirichletMaterials,
                                                       CompMesh *cmeshL, int interfaceMaterial,
                                                       REAL bufferThickness,
                                                       std::map<int,int> &enrichedConnects,
                                                       REAL &effectiveBuffer){

    const int dim = dispMeshG->Dimension();
    GeoMesh *gmeshG = dispMeshG->Reference();
    GeoMesh *gmeshL = cmeshL->Reference();
    effectiveBuffer = std::nan("");

    // Interface of the local model: straight segments between the corner nodes of
    // the local boundary elements of material interfaceMaterial
    std::vector<std::pair<VecDouble, VecDouble>> segments;
    for (auto el : cmeshL->ElementVec()){
        if (!el || !el->Reference()) continue;
        if (el->Reference()->Material() != interfaceMaterial) continue;
        if (el->Dimension() != dim-1) continue;
        VecInt &geoNodes = el->Reference()->getGeometricNodes();
        if (geoNodes.size() < 2){
            std::cout << "SelectEnrichedConnectsBuffer: interface element with less than 2 nodes" << std::endl;
            PanicButton();
            return 0;
        }
        VecDouble a(dim), b(dim);
        for (int k = 0; k < dim; k++){
            a[k] = gmeshL->NodeVec()[geoNodes[0]]->getCoordinateValue(k);
            b[k] = gmeshL->NodeVec()[geoNodes[1]]->getCoordinateValue(k);
        }
        segments.push_back({a, b});
    }
    if (segments.empty() && bufferThickness > 0.){
        std::cout << "SelectEnrichedConnectsBuffer: no local element with material " << interfaceMaterial << std::endl;
        PanicButton();
        return 0;
    }

    auto distanceToInterface = [&](int globalNode){
        VecDouble x(dim);
        for (int k = 0; k < dim; k++) x[k] = gmeshG->NodeVec()[globalNode]->getCoordinateValue(k);
        REAL minDist = std::numeric_limits<REAL>::max();
        for (auto &seg : segments){
            VecDouble ab = seg.second - seg.first;
            const REAL len2 = ab.squaredNorm();
            REAL t = len2 > 0. ? (x - seg.first).dot(ab) / len2 : 0.;
            t = std::min(1., std::max(0., t));
            minDist = std::min(minDist, (x - (seg.first + t*ab)).norm());
        }
        return minDist;
    };

    // Relative tolerance: the buffer boundary usually lies on element edges
    REAL scale = bufferThickness;
    for (auto &seg : segments) scale = std::max(scale, (seg.second - seg.first).norm());
    const REAL tol = 1.e-8 * std::max(scale, REAL(1.e-12));

    std::set<int> forbidden;            // connects that can never be enriched
    std::vector<Element*> coreEls;      // overlapping elements outside the buffer zone

    for (auto el : dispMeshG->ElementVec()){
        if (!el || !el->Reference()) continue;
        const int mat = el->Reference()->Material();
        auto connects = el->getConnectivity();

        if (dirichletMaterials.count(mat)){
            for (auto c : connects) forbidden.insert(c->Index());
            continue;
        }
        if (el->Dimension() != dim) continue;

        bool isCore = (mat == overlappingRegion);
        if (isCore && bufferThickness > 0.){
            VecInt &geoNodes = el->Reference()->getGeometricNodes();
            for (int a = 0; a < geoNodes.size() && isCore; a++){
                if (distanceToInterface(geoNodes[a]) < bufferThickness - tol) isCore = false;
            }
        }
        if (isCore) coreEls.push_back(el);
        else for (auto c : connects) forbidden.insert(c->Index());
    }

    int count = 0;
    for (auto el : coreEls){
        for (auto c : el->getConnectivity()){
            if (forbidden.count(c->Index())) continue;
            if (enrichedConnects.count(c->Index())) continue;
            enrichedConnects[c->Index()] = -1;
            count++;
        }
    }

    // Buffer actually obtained: minimum distance from the support of the
    // enrichment (elements with at least one enriched connect) to the interface
    if (count > 0 && !segments.empty()){
        REAL minDist = std::numeric_limits<REAL>::max();
        for (auto el : coreEls){
            bool inSupport = false;
            for (auto c : el->getConnectivity()) if (enrichedConnects.count(c->Index())) { inSupport = true; break; }
            if (!inSupport) continue;
            VecInt &geoNodes = el->Reference()->getGeometricNodes();
            for (int a = 0; a < geoNodes.size(); a++) minDist = std::min(minDist, distanceToInterface(geoNodes[a]));
        }
        effectiveBuffer = minDist;
    }
    return count;
}
