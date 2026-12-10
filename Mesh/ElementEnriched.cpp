#include "ElementEnriched.h"
#include "Elasticity2D.h"
#include "ElasticityPositional2D.h"
#include "ElasticTruss.h"
#include "PositionalTruss.h"
#include "GlobalLocalEnrichment.h"
#include "MixedGlobalLocalEnrichment.h"
#include "ElementMixed.h"

ElementEnriched::ElementEnriched(int index, Element* localEl, Element* globalEl, CompMesh* cmesh, WeakForm *wf) : Element(){
    this->fIndex = index;
    fMesh = cmesh;
    fLocalElement = localEl;
    fGlobalElement = globalEl;
    this->fWeakForm = wf;
    ElementMixed *mixed = dynamic_cast<ElementMixed*>(globalEl);
    if (mixed){
        this->nLocDOF = mixed->SubElements()[0]->NLocDOF()*2 + mixed->SubElements()[1]->NLocDOF();
    } else {
        this->nLocDOF = globalEl->NLocDOF() * 2;
    }
    this->fReference = localEl->Reference();
    fLocalElement->IntegrationData().fNeedsSol = true;
    fLocalElement->IntegrationData().fNeedsDSol = true;
    fGlobalElement->IntegrationData().fNeedsSol = true;
    fGlobalElement->IntegrationData().fNeedsDSol = true;
};

Element *ElementEnriched::Clone() const {
    return new ElementEnriched(*this);
};

void ElementEnriched::ComputeElContribution(MatrixDouble &jacobianNRMatrix, VecDouble &rhsVector){

    if (!this->fWeakForm) return;

    GlobalLocalEnrichment *globalLocal = dynamic_cast<GlobalLocalEnrichment*>(this->fWeakForm);
    MixedGlobalLocalEnrichment *globalLocalMixed = dynamic_cast<MixedGlobalLocalEnrichment*>(this->fWeakForm);
    
    if (!globalLocal && !globalLocalMixed){
        PanicButton();
        return;
    }
    
    int DIM = fLocalElement->Dimension();
    int index = 0;
    //int elGlobalIndex = globalElementCorrespondence->at(fLocalElement->Index());
    const MatrixDouble &elGlobalXsi = globalNodeCorrespondence->at(fLocalElement->Index());
    // auto intrule = fLeftElement->GetIntRule();
    ElementMixed *mixedGlobal = dynamic_cast<ElementMixed*>(fGlobalElement);
    ElementMixed *mixedLocal = dynamic_cast<ElementMixed*>(fLocalElement);

    // fGlobalElement->IntegrationData().fJacA1 = 0;

    // Integration data of the global sub-elements (mixed case)
    std::vector<IntPointData *> data(2);

    for(int it = 0; it < fLocalElement->getNumberOfIntegrationPoints(); it++){

        // //Defines the integration points adimentional coordinates 
        for (int k = 0; k < DIM; k++){
            REAL coord = fLocalElement->IntegPointCoordinate(index,k);
            fLocalElement->IntegrationData().fAdimCoord[k] = coord;
            fGlobalElement->IntegrationData().fAdimCoord[k] = elGlobalXsi(index,k); 
        }         

        // //Returns the quadrature integration weight
        fLocalElement->IntegrationData().fWeight = fLocalElement->IntegPointWeight(index);
        fGlobalElement->IntegrationData().fWeight = fLocalElement->IntegPointWeight(index);

        //Computes the jacobian matrix
        fLocalElement->Reference()->ComputeJacobian(fLocalElement->IntegrationData());
        fGlobalElement->Reference()->ComputeJacobian(fGlobalElement->IntegrationData());

        //Computes spatial derivatives
        fLocalElement->ComputeSpatialDerivatives();
        if (mixedGlobal){
            for (int i = 0; i < mixedGlobal->SubElements().size(); i++){
                mixedGlobal->SubElements()[i]->IntegrationData().fAdimCoord = fGlobalElement->IntegrationData().fAdimCoord;
                mixedGlobal->SubElements()[i]->IntegrationData().fWeight = fGlobalElement->IntegrationData().fWeight;
                mixedGlobal->SubElements()[i]->IntegrationData().fA0 = fGlobalElement->IntegrationData().fA0;
                mixedGlobal->SubElements()[i]->IntegrationData().fA0Inv = fGlobalElement->IntegrationData().fA0Inv;
                mixedGlobal->SubElements()[i]->IntegrationData().fAxes0 = fGlobalElement->IntegrationData().fAxes0;
                mixedGlobal->SubElements()[i]->IntegrationData().fJacA0 = fGlobalElement->IntegrationData().fJacA0;
                mixedGlobal->SubElements()[i]->IntegrationData().fX = fGlobalElement->IntegrationData().fX;

                //Computes spatial derivatives
                mixedGlobal->SubElements()[i]->ComputeSpatialDerivatives();
                mixedGlobal->SubElements()[i]->interpolateSolution();
                mixedGlobal->SubElements()[i]->interpolateSolDerivatives();
                data[i] = &mixedGlobal->SubElements()[i]->IntegrationData();
            }
            for (int i = 0; i < mixedLocal->SubElements().size(); i++){
                mixedLocal->SubElements()[i]->IntegrationData().fAdimCoord = fLocalElement->IntegrationData().fAdimCoord;
                mixedLocal->SubElements()[i]->IntegrationData().fWeight = fLocalElement->IntegrationData().fWeight;
                mixedLocal->SubElements()[i]->IntegrationData().fA0 = fLocalElement->IntegrationData().fA0;
                mixedLocal->SubElements()[i]->IntegrationData().fA0Inv = fLocalElement->IntegrationData().fA0Inv;
                mixedLocal->SubElements()[i]->IntegrationData().fAxes0 = fLocalElement->IntegrationData().fAxes0;
                mixedLocal->SubElements()[i]->IntegrationData().fJacA0 = fLocalElement->IntegrationData().fJacA0;
                mixedLocal->SubElements()[i]->IntegrationData().fX = fLocalElement->IntegrationData().fX;

                //Computes spatial derivatives
                mixedLocal->SubElements()[i]->ComputeSpatialDerivatives();
                mixedLocal->SubElements()[i]->interpolateSolution();
                mixedLocal->SubElements()[i]->interpolateSolDerivatives();
            }
            
        } else {
            fGlobalElement->ComputeSpatialDerivatives();
            if (fGlobalElement->IntegrationData().fNeedsSol) fGlobalElement->interpolateSolution();
            if (fGlobalElement->IntegrationData().fNeedsDSol) fGlobalElement->interpolateSolDerivatives();
        }
        

        if (fLocalElement->IntegrationData().fNeedsSol) fLocalElement->interpolateSolution();
        if (fLocalElement->IntegrationData().fNeedsDSol) fLocalElement->interpolateSolDerivatives();
        
        //Computes the element diffusion/viscosity matrix
        if (globalLocal) globalLocal->ComputeStiffness(index, fLocalElement->IntegrationData(), fGlobalElement->IntegrationData(), jacobianNRMatrix);
        if (globalLocalMixed) globalLocalMixed->ComputeStiffness(index, fLocalElement->IntegrationData(), data, jacobianNRMatrix);

        //Computes the RHS vector
        if (globalLocal) globalLocal->ComputeResidual(index, fLocalElement->IntegrationData(), fGlobalElement->IntegrationData(), rhsVector); 
        if (globalLocalMixed) globalLocalMixed->ComputeResidual(index, fLocalElement->IntegrationData(), data, rhsVector); 

        index++;        
    };

    if (globalLocal) AccountForEnrichment(jacobianNRMatrix, rhsVector);
    if (globalLocalMixed) AccountForEnrichmentMixed(jacobianNRMatrix, rhsVector);

    // if (globalLocal){
    //     std::cout << "Global index: " << fGlobalElement->Index() << ", Local index: " << fLocalElement->Index() << '\n';
    //     std::cout << "Área global: " << fGlobalElement->IntegrationData().fJacA0 << '\n';
    //     std::cout << "Área global/local: " << fGlobalElement->IntegrationData().fJacA1 << '\n';
    // }
    // if (globalLocalMixed){
    //     std::cout << "Global index: " << fGlobalElement->Index() << ", Local index: " << fLocalElement->Index() << '\n';
    //     std::cout << "Área global: " << mixedGlobal->SubElements()[0]->IntegrationData().fJacA0 << '\n';
    //     std::cout << "Área global/local: " << mixedGlobal->SubElements()[0]->IntegrationData().fJacA1 << '\n';
    // }
   
    //PrintMathematica(jacobianNRMatrix, "Stiffness");
    // std::cout << "Stiffness \n" << jacobianNRMatrix << '\n';
    // std::cout << "Rhs \n" << rhsVector << '\n';

    return;
};

//------------------------------------------------------------------------------
// ElementEnriched::ComputeError
//------------------------------------------------------------------------------
// Accumulates in "errors" the squared error norms of the ENRICHED global solution
// (standard global FEM + global-local enrichment) with respect to the exact
// solution, restricted to the region covered by this enriched element.
//
// Geometry / integration domain
// -----------------------------
// An ElementEnriched is built from one local element (fLocalElement) lying inside
// one global element (fGlobalElement). The global elements covered by the local
// mesh have their weak form removed (see MEFGGlobalLocalTools::CreateEnrichedModel
// and CreateMixedEnrichedModel), so they are skipped by ElementT::ComputeError and
// ElementMixed::ComputeError. Their area is integrated here instead, one local
// sub-cell at a time. The union of the enriched elements plus the non-overlapped
// global elements therefore covers the whole domain exactly once.
//
// Enriched approximation (displacement)
// -------------------------------------
// The approximation is the same one used to build the stiffness matrix in
// GlobalLocalEnrichment::ComputeStiffness and
// MixedGlobalLocalEnrichment::ComputeStiffness. For each displacement component c:
//
//   u_h^c(x) = sum_i N_i(x) u_i^c  +  sum_{i in E} N_i(x) uL^c(x) a_i^c
//
// and its gradient follows from the product rule:
//
//   du_h^c/dx_k = sum_i dN_i/dx_k u_i^c
//               + sum_{i in E} ( dN_i/dx_k uL^c(x) + N_i(x) duL^c/dx_k ) a_i^c
//
// where
//   N_i   : displacement shape functions of the GLOBAL element at the point x;
//   u_i   : standard displacement DOFs of the global connects;
//   E     : set of global connects that are enriched (map connectEnrichment);
//   a_i   : enriched DOFs, stored in the extra connects created for E;
//   uL    : local displacement (from the local problem), interpolated by the
//           LOCAL element at the same point x. It works as the enrichment function.
//
// Mixed formulation (displacement + pressure)
// -------------------------------------------
// Global and local elements are ElementMixed: SubElements()[0] interpolates the
// displacement, SubElements()[1] the pressure. Only the displacement is enriched,
// so the pressure is the standard global one:
//
//   p_h(x) = sum_j M_j(x) p_j
//
// with M_j the pressure shape functions of the global element.
//
// Error norms
// -----------
// The enrichment weak forms (GlobalLocalEnrichment, MixedGlobalLocalEnrichment)
// have no exact solution or error norms. So, once the enriched solution is known
// at an integration point, it is handed to the weak form of the LOCAL element:
//   - Elasticity2D::ComputeError(IntPointData&)                 (standard case);
//   - MixedElasticity::ComputeError(std::vector<IntPointData*>&) (mixed case).
// That weak form holds the exact solution and the material data, so the norms are
// exactly the ones used for the standard global and local meshes, and the three
// results can be compared directly. The values are squared:
// Analysis::PostProcessError takes the square root after summing all elements.
//------------------------------------------------------------------------------
void ElementEnriched::ComputeError(VecDouble &errors){

    errors.setZero();

    // Boundary enriched elements (Neumann overlapping boundary, dimension-1) do
    // not contribute to domain error norms.
    if (this->Dimension() != this->Mesh()->Dimension()) return;

    // Weak form used ONLY to evaluate the error norms (it owns the exact solution).
    // For mixed elements it is the weak form of the local ElementMixed itself
    // (e.g. MixedElasticity), not of its sub-elements.
    WeakForm *errorWF = fLocalElement->GetWeakForm();
    if (!errorWF || !errorWF->GetExactSolution()){
        std::cout << "ElementEnriched::ComputeError: local weak form without exact solution\n";
        PanicButton();
        return;
    }

    ElementMixed *mixedGlobal = dynamic_cast<ElementMixed*>(fGlobalElement);
    ElementMixed *mixedLocal  = dynamic_cast<ElementMixed*>(fLocalElement);
    if (static_cast<bool>(mixedGlobal) != static_cast<bool>(mixedLocal)){
        // Global and local models must use the same kind of formulation
        PanicButton();
        return;
    }
    const bool isMixed = (mixedGlobal != nullptr);

    const int DIM = fLocalElement->Dimension();
    // Number of displacement components (the only enriched field)
    const int nstateU = DIM;

    // Elements that interpolate the DISPLACEMENT: the element itself in the
    // standard case, the first sub-element in the mixed case.
    Element *globalDisp = isMixed ? mixedGlobal->SubElements()[0] : fGlobalElement;
    Element *localDisp  = isMixed ? mixedLocal->SubElements()[0]  : fLocalElement;

    // Parametric coordinates, in the GLOBAL element, of each integration point of
    // the LOCAL element: row = integration point, column = parametric direction.
    // Computed beforehand by MEFGGlobalLocalTools::LocalToGlobalCorrespondence.
    const MatrixDouble &elGlobalXsi = globalNodeCorrespondence->at(fLocalElement->Index());

    // Integration-point data of the (outer) elements, used to compute the
    // jacobian. In the mixed case it is copied to the sub-elements afterwards.
    IntPointData &ldata = fLocalElement->IntegrationData();
    IntPointData &gdata = fGlobalElement->IntegrationData();
    ldata.fAdimCoord.resize(DIM);
    gdata.fAdimCoord.resize(DIM);

    // Displacement data: ldispData gives x, weight, jacobian and uL; gdispData
    // gives N_i, dN_i/dx and the standard part of the global displacement.
    IntPointData &ldispData = localDisp->IntegrationData();
    IntPointData &gdispData = globalDisp->IntegrationData();
    ldispData.fSol.resize(nstateU);
    ldispData.fDSolDx.resize(nstateU, DIM);
    gdispData.fSol.resize(nstateU);
    gdispData.fDSolDx.resize(nstateU, DIM);

    // 1. Enriched DOFs a_i, one row per displacement shape function of the global
    //    element (zero rows for non-enriched connects).
    MatrixDouble aEnr = GatherEnrichedDOFs(globalDisp, nstateU);

    // 2. Loop over the integration points of the LOCAL element.
    for (int ip = 0; ip < fLocalElement->getNumberOfIntegrationPoints(); ip++){

        // Same physical point x seen from both elements: local parametric
        // coordinates from the local quadrature rule, global parametric
        // coordinates from the precomputed correspondence.
        for (int k = 0; k < DIM; k++){
            ldata.fAdimCoord[k] = fLocalElement->IntegPointCoordinate(ip,k);
            gdata.fAdimCoord[k] = elGlobalXsi(ip,k);
        }
        // The weight belongs to the local quadrature. Only the local one is used to
        // integrate; gdata receives it for consistency.
        ldata.fWeight = fLocalElement->IntegPointWeight(ip);
        gdata.fWeight = ldata.fWeight;

        // Jacobian and physical coordinates x (fX) at the point, for both elements.
        fLocalElement->Reference()->ComputeJacobian(ldata);
        fGlobalElement->Reference()->ComputeJacobian(gdata);

        if (isMixed){
            // ElementMixed does not compute shape functions nor interpolate by
            // itself: the geometric data is copied to each sub-element, which then
            // computes its own shape functions and interpolates its own field
            // (same procedure as in ElementMixed::ComputeError).
            SyncMixedSubElements(mixedLocal, ldata);
            SyncMixedSubElements(mixedGlobal, gdata);
        } else {
            // Shape functions and their physical derivatives (fPhi, fDPhiX0)
            fLocalElement->ComputeSpatialDerivatives();
            fGlobalElement->ComputeSpatialDerivatives();
            // Local displacement uL(x) and grad uL(x): the enrichment function
            fLocalElement->interpolateSolution();
            fLocalElement->interpolateSolDerivatives();
            // Standard part: sum_i N_i u_i and its gradient. The global element's
            // connectivity contains only the standard connects, so the enriched
            // DOFs are not included here.
            fGlobalElement->interpolateSolution();
            fGlobalElement->interpolateSolDerivatives();
        }

        // 3. Enriched displacement u_h and grad u_h at x.
        VecDouble uh;
        MatrixDouble duh;
        EnrichedDisplacement(gdispData, ldispData, aEnr, uh, duh);

        // 4. Error contribution.
        // The weak form's ComputeError reads from the integration data:
        //   fX              -> point where the exact solution is evaluated;
        //   fWeight, fJacA0 -> integration measure (local quadrature and local
        //                      jacobian, since we integrate over the local sub-cell);
        //   fSol, fDSolDx   -> numerical solution, here replaced by the enriched one.
        // A copy of the local data is used so the local element's own data is
        // not changed.
        IntPointData errDisp = ldispData;
        errDisp.fSol = uh;
        errDisp.fDSolDx = duh;

        if (isMixed){
            // MixedElasticity::ComputeError expects {displacement, pressure}.
            // It takes x and the integration measure from data[0] (displacement)
            // and only fSol[0] from data[1], so the global pressure p_h(x),
            // already interpolated by the global pressure sub-element, is used as
            // it is.
            IntPointData errPres = mixedGlobal->SubElements()[1]->IntegrationData();
            std::vector<IntPointData*> errData = {&errDisp, &errPres};
            errorWF->ComputeError(errData, errors);
        } else {
            errorWF->ComputeError(errDisp, errors);
        }
    }
}

// Enriched DOFs a_i^c of the displacement field, stored as a matrix with one row
// per displacement connect of the global element (row i <-> shape function N_i)
// and one column per component c. Rows of non-enriched connects stay zero, so the
// sum over E in EnrichedDisplacement can simply run over all i.
// connectEnrichment maps: global connect index -> enriched connect index. The
// enriched connect is one of the extra connects appended to fConnect, and its
// solution vector holds a_i after LinearAnalysis has loaded the solution.
MatrixDouble ElementEnriched::GatherEnrichedDOFs(Element *globalDisp, int nstate){

    auto globalConnects = globalDisp->getConnectivity();
    const int nphi = static_cast<int>(globalConnects.size());
    MatrixDouble aEnr(nphi, nstate);
    aEnr.setZero();
    for (int i = 0; i < nphi; i++){
        // find() (not operator[]) so that non-enriched connects are not inserted
        // in the map.
        auto itEnr = connectEnrichment->find(globalConnects[i]->Index());
        // Valid enriched connects are created after the original ones, so their
        // index is always > 0 (-1 marks a connect selected but not created yet).
        if (itEnr == connectEnrichment->end() || itEnr->second <= 0) continue;
        for (auto c : fConnect){
            if (c->Index() != itEnr->second) continue;
            for (int k = 0; k < nstate; k++) aEnr(i,k) = c->GetSolution(k);
            break;
        }
    }
    return aEnr;
}

// Copies the geometric data of the outer ElementMixed integration point (already
// computed by ComputeJacobian) to its sub-elements, then each sub-element computes
// its shape functions and interpolates its own field (displacement or pressure).
void ElementEnriched::SyncMixedSubElements(ElementMixed *mixed, IntPointData &data){

    for (auto sub : mixed->SubElements()){
        IntPointData &subData = sub->IntegrationData();
        subData.fAdimCoord = data.fAdimCoord;
        subData.fWeight    = data.fWeight;
        subData.fA0        = data.fA0;
        subData.fA0Inv     = data.fA0Inv;
        subData.fAxes0     = data.fAxes0;
        subData.fJacA0     = data.fJacA0;
        subData.fX         = data.fX;

        sub->ComputeSpatialDerivatives();
        sub->interpolateSolution();
        sub->interpolateSolDerivatives();
    }
}

// Enriched displacement and its gradient at the current integration point:
//   u_h   = (standard part, already in gdisp.fSol)    + sum_i N_i uL a_i
//   du_h  = (standard part, already in gdisp.fDSolDx) + sum_i (dN_i uL + N_i duL) a_i
// gdisp: global displacement data (N_i, dN_i/dx, standard solution);
// ldisp: local displacement data (uL, grad uL).
void ElementEnriched::EnrichedDisplacement(IntPointData &gdisp, IntPointData &ldisp,
                                           const MatrixDouble &aEnr,
                                           VecDouble &uh, MatrixDouble &duh){

    const int nphi   = static_cast<int>(aEnr.rows());
    const int nstate = static_cast<int>(aEnr.cols());
    const int DIM    = static_cast<int>(gdisp.fDPhiX0.rows());

    uh  = gdisp.fSol;
    duh = gdisp.fDSolDx;
    for (int i = 0; i < nphi; i++){
        for (int c = 0; c < nstate; c++){
            if (aEnr(i,c) == 0.) continue; // non-enriched connect: no contribution
            uh[c] += gdisp.fPhi[i] * ldisp.fSol[c] * aEnr(i,c);
            for (int k = 0; k < DIM; k++){
                duh(c,k) += (gdisp.fDPhiX0(k,i) * ldisp.fSol[c]
                           + gdisp.fPhi[i] * ldisp.fDSolDx(c,k)) * aEnr(i,c);
            }
        }
    }
}



//------------------------------------------------------------------------------
// Local DOF reordering of the enrichment
//------------------------------------------------------------------------------
// The enrichment weak forms compute the element matrix with one enriched block
// per shape function of the global element (enriched or not):
//
//   [ standard DOFs | enriched DOFs of global connect 0, 1, ..., n-1 (| pressure) ]
//
// The element connectivity, however, contains only the enriched connects that
// exist. AccountForEnrichment* keeps the rows/columns of the existing DOFs, in
// the order of the connectivity, and drops the others. The map is the same for
// every call (it depends only on the connectivity), so it is built once and
// stored in fKeptDofs: new DOF a <- old DOF fKeptDofs[a].
//------------------------------------------------------------------------------

void ElementEnriched::AccountForEnrichment(MatrixDouble &Stiffness, VecDouble &Rhs){

    if (!fDofMapReady){
        if (!BuildEnrichmentDofMap(static_cast<int>(Stiffness.rows()))) return;
    }
    if (fDofMapIdentity) return;
    ApplyEnrichmentDofMap(Stiffness, Rhs);
}

void ElementEnriched::AccountForEnrichmentMixed(MatrixDouble &Stiffness, VecDouble &Rhs){

    if (!fDofMapReady){
        if (!BuildEnrichmentDofMapMixed(static_cast<int>(Stiffness.rows()))) return;
    }
    if (fDofMapIdentity) return;
    ApplyEnrichmentDofMap(Stiffness, Rhs);
}

void ElementEnriched::ApplyEnrichmentDofMap(MatrixDouble &Stiffness, VecDouble &Rhs) const {

    const int n = static_cast<int>(fKeptDofs.size());
    MatrixDouble StiffnessCorrect(n, n);
    VecDouble RhsCorrect(n);

    for (int b = 0; b < n; b++){
        const int jold = fKeptDofs[b];
        for (int a = 0; a < n; a++){
            const int iold = fKeptDofs[a];
            StiffnessCorrect(a,b) = (iold < 0 || jold < 0) ? 0. : Stiffness(iold, jold);
        }
        RhsCorrect[b] = (jold < 0) ? 0. : Rhs[jold];
    }

    Stiffness.swap(StiffnessCorrect);
    Rhs.swap(RhsCorrect);
}

// Standard (Elasticity2D-like) enrichment. Old layout, with nglobalDOF the number
// of DOFs of the global element and nstate DOFs per connect:
//   [0, nglobalDOF)                         standard DOFs
//   nglobalDOF + i*nstate + j               enriched DOF j of global connect i
// New layout: standard DOFs, then the enriched connects in the order of
// fConnect (fConnect = global connects followed by the enriched connects).
bool ElementEnriched::BuildEnrichmentDofMap(int nOldDofs){

    const int nglobalDOF = fGlobalElement->NLocDOF();
    const int nGlobalConnects = fGlobalElement->NSides();

    int nNewDofs = 0;
    for (Connect *c : fConnect) nNewDofs += c->GetNStateVariables() * c->GetNShapeFunctions();

    fKeptDofs.assign(nNewDofs, -1);
    for (int i = 0; i < nglobalDOF && i < nNewDofs; i++) fKeptDofs[i] = i;

    auto &globalConnects = fGlobalElement->getConnectivity();
    for (size_t i = 0; i < globalConnects.size(); i++){
        // find() (not operator[]): operator[] would insert non-enriched connects
        // in the map with value 0
        auto itEnr = connectEnrichment->find(globalConnects[i]->Index());
        if (itEnr == connectEnrichment->end() || itEnr->second <= 0) continue;

        int ic = -1;
        for (int k = 0; k < static_cast<int>(fConnect.size()); k++){
            if (fConnect[k]->Index() == itEnr->second){ ic = k; break; }
        }
        if (ic < 0){
            // The enriched connect is not in this element's connectivity
            PanicButton();
            return false;
        }
        const int locConnectIndex = ic - nGlobalConnects;
        const int nstate = fConnect[ic]->GetNStateVariables();
        const int ndof   = fConnect[ic]->GetNShapeFunctions() * nstate;
        for (int j = 0; j < ndof; j++){
            const int inew = nglobalDOF + locConnectIndex*nstate + j;
            const int iold = nglobalDOF + static_cast<int>(i)*nstate + j;
            if (inew < 0 || inew >= nNewDofs || iold >= nOldDofs){
                PanicButton();
                return false;
            }
            fKeptDofs[inew] = iold;
        }
    }

    fDofMapIdentity = false;
    fDofMapReady = true;
    return true;
}

// Mixed (displacement + pressure) enrichment. Old layout:
//   [0, nglobalDOF)                         standard displacement DOFs
//   oldEnrichedStart[i] + j                 enriched DOF j of displacement connect i
//   oldPressureOffset + ...                 pressure DOFs
// New layout: standard displacement DOFs, enriched connects (in the order of
// fConnect) and pressure DOFs.
bool ElementEnriched::BuildEnrichmentDofMapMixed(int nOldDofs){

    // Boundary enriched elements: matrix used as computed
    if (this->Dimension() != this->Mesh()->Dimension()){
        fKeptDofs.clear();
        fDofMapIdentity = true;
        fDofMapReady = true;
        return true;
    }

    ElementMixed *mixed = dynamic_cast<ElementMixed*>(fGlobalElement);
    if (!mixed) {
        PanicButton();
        return false;
    }

    auto &globalConnects = fGlobalElement->getConnectivity();
    const int nGlobalConnects = static_cast<int>(globalConnects.size());
    const int nPressureConnects = static_cast<int>(mixed->SubElements()[1]->getConnectivity().size());
    if (nPressureConnects > nGlobalConnects) {
        PanicButton();
        return false;
    }
    const int nDispGlobalConnects = nGlobalConnects - nPressureConnects;
    const int nglobalDOF = mixed->SubElements()[0]->NLocDOF();

    // Start of the enriched block of each displacement connect (old layout)
    std::vector<int> oldEnrichedStart(nDispGlobalConnects + 1, 0);
    oldEnrichedStart[0] = nglobalDOF;
    for (int ic = 0; ic < nDispGlobalConnects; ic++) {
        Connect *c = globalConnects[ic];
        oldEnrichedStart[ic + 1] = oldEnrichedStart[ic] + c->GetNShapeFunctions() * c->GetNStateVariables();
    }
    const int oldPressureOffset = oldEnrichedStart[nDispGlobalConnects];

    // Enriched connects present in this element, sorted by position in fConnect
    struct EnrichedInfo { int localConnectIndex; int oldStart; int ndof; };
    std::vector<EnrichedInfo> enrichedInfos;
    for (int ig = 0; ig < nDispGlobalConnects; ig++) {
        auto it = connectEnrichment->find(globalConnects[ig]->Index());
        if (it == connectEnrichment->end() || it->second <= 0) continue;

        int localConnectIndex = -1;
        for (int iloc = 0; iloc < static_cast<int>(fConnect.size()); iloc++) {
            if (fConnect[iloc]->Index() == it->second) { localConnectIndex = iloc; break; }
        }
        if (localConnectIndex < 0) {
            PanicButton();
            return false;
        }
        Connect *c = fConnect[localConnectIndex];
        enrichedInfos.push_back({localConnectIndex, oldEnrichedStart[ig],
                                 c->GetNShapeFunctions() * c->GetNStateVariables()});
    }
    std::sort(enrichedInfos.begin(), enrichedInfos.end(),
              [](const EnrichedInfo &a, const EnrichedInfo &b) {
                  return a.localConnectIndex < b.localConnectIndex;
              });

    // New -> old
    fKeptDofs.clear();
    for (int idof = 0; idof < nglobalDOF; idof++) fKeptDofs.push_back(idof);
    for (const auto &info : enrichedInfos) {
        for (int idof = 0; idof < info.ndof; idof++) fKeptDofs.push_back(info.oldStart + idof);
    }
    const int pressureStartConnect = static_cast<int>(fConnect.size()) - nPressureConnects;
    if (pressureStartConnect < 0) {
        PanicButton();
        return false;
    }
    int pressureOffset = 0;
    for (int ic = pressureStartConnect; ic < static_cast<int>(fConnect.size()); ic++) {
        Connect *c = fConnect[ic];
        const int ndof = c->GetNShapeFunctions() * c->GetNStateVariables();
        for (int idof = 0; idof < ndof; idof++) fKeptDofs.push_back(oldPressureOffset + pressureOffset + idof);
        pressureOffset += ndof;
    }

    // Consistency: every old DOF valid and used at most once
    std::vector<char> used(nOldDofs, 0);
    for (int iold : fKeptDofs) {
        if (iold < 0 || iold >= nOldDofs || used[iold]) {
            PanicButton();
            return false;
        }
        used[iold] = 1;
    }

    fDofMapIdentity = false;
    fDofMapReady = true;
    return true;
}
