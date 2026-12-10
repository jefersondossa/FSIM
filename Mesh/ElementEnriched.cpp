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
    MatrixDouble elGlobalXsi = globalNodeCorrespondence->at(fLocalElement->Index());
    // auto intrule = fLeftElement->GetIntRule();
    ElementMixed *mixedGlobal = dynamic_cast<ElementMixed*>(fGlobalElement);
    ElementMixed *mixedLocal = dynamic_cast<ElementMixed*>(fLocalElement);

    // fGlobalElement->IntegrationData().fJacA1 = 0;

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
        std::vector<IntPointData *> data(2);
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
    MatrixDouble elGlobalXsi = globalNodeCorrespondence->at(fLocalElement->Index());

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



void ElementEnriched::AccountForEnrichment(MatrixDouble &Stiffness, VecDouble &Rhs){

    //Resize the stiffnes matrix and vector to account only the enriched DOFs
    int nDOFcorrect=0;
    int nglobalDOF = fGlobalElement->NLocDOF();
    for (int i = 0; i < fConnect.size(); i++){
        Connect *c = fConnect[i];
        nDOFcorrect += c->GetNStateVariables() * c->GetNShapeFunctions();
    }

    MatrixDouble StiffnessCorrect(nDOFcorrect, nDOFcorrect);
    VecDouble RhsCorrect(nDOFcorrect);
    StiffnessCorrect.setZero(); RhsCorrect.setZero();
    //Account the standard DOFs in the stiffness matrix and rhs vector
    for (int i = 0; i < nglobalDOF; i++){
        RhsCorrect[i] = Rhs[i];
        for (int j = 0; j < nglobalDOF; j++){
            StiffnessCorrect(i,j) = Stiffness(i,j);   
        }
    }

    //Account the enriched DOFs in the stiffness matrix and rhs vector
    std::set<int> locIndexes;
    std::map<int,int> locIndToEnrichIndex;
    auto globalConnects = fGlobalElement->getConnectivity();
    for (size_t i = 0; i < globalConnects.size(); i++){
        // find() instead of operator[]: operator[] would insert every non-enriched
        // connect in the map with value 0, and code that reads the map later
        // (e.g. GatherEnrichedDOFs) would take connect 0 as an enriched connect.
        auto itEnr = connectEnrichment->find(globalConnects[i]->Index());
        if (itEnr == connectEnrichment->end() || itEnr->second <= 0) continue;
        int enrichConnectIndex = itEnr->second;
        Connect *c = nullptr;
        int locConnectIndex = -1;
        for(int ic = 0; ic < fConnect.size(); ic++) {
            if(fConnect[ic]->Index() == enrichConnectIndex) {
                c = fConnect[ic];
                locConnectIndex = ic;
                locIndToEnrichIndex[locConnectIndex-fGlobalElement->NSides()] = i;
                break;
            }
        }
        if (!c){
            // The enriched connect is not in this element's connectivity
            PanicButton();
            return;
        }
        locConnectIndex -= fGlobalElement->NSides();
        locIndexes.insert(locConnectIndex);
        int nshapei = c->GetNShapeFunctions();
        int nstatei = c->GetNStateVariables();
        for (int j = 0; j < nshapei*nstatei; j++){
            RhsCorrect[nglobalDOF + locConnectIndex*nstatei + j] = Rhs[nglobalDOF + i*nstatei + j];
            //Global DOFs x Enriched DOFs
            for (int k = 0; k < nglobalDOF; k++){
                StiffnessCorrect(nglobalDOF + locConnectIndex*nstatei + j,k) = Stiffness(nglobalDOF + i*nstatei + j, k);   
                StiffnessCorrect(k,nglobalDOF + locConnectIndex*nstatei + j) = Stiffness(k,nglobalDOF + i*nstatei + j);   
            }
            for (int k = 0; k < nshapei*nstatei; k++){
                //Enriched DOFs x Enriched DOFs - Diagonal
                StiffnessCorrect(nglobalDOF + locConnectIndex*nstatei + j,nglobalDOF + locConnectIndex*nstatei + k) = Stiffness(nglobalDOF + i*nstatei + j,nglobalDOF + i*nstatei + k);   
                //Enriched DOFs x Enriched DOFs - Off-diagonal
                for (auto locconnect:locIndexes){
                    if (locconnect == locConnectIndex) continue;
                    StiffnessCorrect(nglobalDOF + locConnectIndex*nstatei + j,nglobalDOF + locconnect*nstatei + k) = Stiffness(nglobalDOF + i*nstatei + j,nglobalDOF + locIndToEnrichIndex[locconnect]*nstatei + k);
                    StiffnessCorrect(nglobalDOF + locconnect*nstatei + k,nglobalDOF + locConnectIndex*nstatei + j) = Stiffness(nglobalDOF + locIndToEnrichIndex[locconnect]*nstatei + k,nglobalDOF + i*nstatei + j);
                }
            }
        }
    }
    // std::cout << "Stiffness before \n" << jacobianNRMatrix << '\n';
    // std::cout << "Rhs \n" << rhsVector << '\n';

    
    Stiffness = StiffnessCorrect;
    Rhs = RhsCorrect;

}


void ElementEnriched::AccountForEnrichmentMixed(MatrixDouble &Stiffness,
                                                VecDouble &Rhs)
{
    if (this->Dimension() != this->Mesh()->Dimension()) return;

    ElementMixed *mixed = dynamic_cast<ElementMixed*>(fGlobalElement);
    if (!mixed) {
        PanicButton();
        return;
    }

    if (Stiffness.rows() != Stiffness.cols()) {
        PanicButton();
        return;
    }

    if (Rhs.size() != Stiffness.rows()) {
        PanicButton();
        return;
    }

    auto globalConnects = fGlobalElement->getConnectivity();

    const int nGlobalConnects = static_cast<int>(globalConnects.size());
    const int nPressureConnects =
        static_cast<int>(mixed->SubElements()[1]->getConnectivity().size());

    if (nPressureConnects > nGlobalConnects) {
        PanicButton();
        return;
    }

    const int nDispGlobalConnects = nGlobalConnects - nPressureConnects;

    const int nglobalDOF = mixed->SubElements()[0]->NLocDOF();

    // ------------------------------------------------------------
    // Original assumed layout:
    //
    // [ standard displacement DOFs ]
    // [ candidate enriched displacement DOFs ]
    // [ pressure DOFs ]
    // ------------------------------------------------------------

    std::vector<int> keptOldDofs;

    // ------------------------------------------------------------
    // 1. Keep standard displacement DOFs
    // ------------------------------------------------------------
    for (int idof = 0; idof < nglobalDOF; idof++) {
        keptOldDofs.push_back(idof);
    }

    // ------------------------------------------------------------
    // 2. Build accumulated offsets for candidate enriched DOFs
    // ------------------------------------------------------------
    std::vector<int> oldEnrichedStart(nDispGlobalConnects + 1, 0);
    oldEnrichedStart[0] = nglobalDOF;

    for (int ic = 0; ic < nDispGlobalConnects; ic++) {

        Connect *c = globalConnects[ic];

        const int ndof =
            c->GetNShapeFunctions() *
            c->GetNStateVariables();

        oldEnrichedStart[ic + 1] = oldEnrichedStart[ic] + ndof;
    }

    const int oldPressureOffset = oldEnrichedStart[nDispGlobalConnects];

    // ------------------------------------------------------------
    // 3. Identify existing enriched connects in this element
    // ------------------------------------------------------------
    struct EnrichedInfo {
        int localConnectIndex;
        int globalDispConnectIndex;
        int oldStart;
        int ndof;
    };

    std::vector<EnrichedInfo> enrichedInfos;

    for (int ig = 0; ig < nDispGlobalConnects; ig++) {

        const int globalConnectIndex = globalConnects[ig]->Index();

        auto it = connectEnrichment->find(globalConnectIndex);
        if (it == connectEnrichment->end()) continue;

        const int enrichedConnectIndex = it->second;

        Connect *localConnect = nullptr;
        int localConnectIndex = -1;

        for (int iloc = 0; iloc < static_cast<int>(fConnect.size()); iloc++) {
            if (fConnect[iloc]->Index() == enrichedConnectIndex) {
                localConnect = fConnect[iloc];
                localConnectIndex = iloc;
                break;
            }
        }

        if (!localConnect || localConnectIndex < 0) {
            PanicButton();
            return;
        }

        const int ndof =
            localConnect->GetNShapeFunctions() *
            localConnect->GetNStateVariables();

        const int oldStart = oldEnrichedStart[ig];

        enrichedInfos.push_back({
            localConnectIndex,
            ig,
            oldStart,
            ndof
        });
    }

    std::sort(
        enrichedInfos.begin(),
        enrichedInfos.end(),
        [](const EnrichedInfo &a, const EnrichedInfo &b) {
            return a.localConnectIndex < b.localConnectIndex;
        }
    );

    // ------------------------------------------------------------
    // 4. Keep enriched DOFs that actually exist in this element
    // ------------------------------------------------------------
    for (const auto &info : enrichedInfos) {

        for (int idof = 0; idof < info.ndof; idof++) {

            const int oldDof = info.oldStart + idof;

            if (oldDof < 0 || oldDof >= Stiffness.rows()) {
                PanicButton();
                return;
            }

            keptOldDofs.push_back(oldDof);
        }
    }

    // ------------------------------------------------------------
    // 5. Keep pressure DOFs
    // ------------------------------------------------------------
    const int pressureStartConnect =
        static_cast<int>(fConnect.size()) - nPressureConnects;

    if (pressureStartConnect < 0) {
        PanicButton();
        return;
    }

    int pressureOffset = 0;

    for (int ic = pressureStartConnect;
         ic < static_cast<int>(fConnect.size());
         ic++)
    {
        Connect *c = fConnect[ic];

        const int ndof =
            c->GetNShapeFunctions() *
            c->GetNStateVariables();

        for (int idof = 0; idof < ndof; idof++) {

            const int oldDof =
                oldPressureOffset +
                pressureOffset +
                idof;

            if (oldDof < 0 || oldDof >= Stiffness.rows()) {
                PanicButton();
                return;
            }

            keptOldDofs.push_back(oldDof);
        }

        pressureOffset += ndof;
    }

    // ------------------------------------------------------------
    // 6. Build old-to-new DOF map
    // ------------------------------------------------------------
    std::vector<int> oldToNew(Stiffness.rows(), -1);

    for (int newDof = 0; newDof < static_cast<int>(keptOldDofs.size()); newDof++) {

        const int oldDof = keptOldDofs[newDof];

        if (oldDof < 0 || oldDof >= Stiffness.rows()) {
            PanicButton();
            return;
        }

        if (oldToNew[oldDof] != -1) {
            // Same old DOF inserted twice
            PanicButton();
            return;
        }

        oldToNew[oldDof] = newDof;
    }

    const int nCorrectDOF = static_cast<int>(keptOldDofs.size());

    MatrixDouble StiffnessCorrect(nCorrectDOF, nCorrectDOF);
    VecDouble RhsCorrect(nCorrectDOF);

    StiffnessCorrect.setZero();
    RhsCorrect.setZero();

    // ------------------------------------------------------------
    // 7. Copy RHS and stiffness matrix using the map
    // ------------------------------------------------------------
    for (int iold = 0; iold < Stiffness.rows(); iold++) {

        const int inew = oldToNew[iold];

        if (inew < 0) continue;

        RhsCorrect[inew] = Rhs[iold];

        for (int jold = 0; jold < Stiffness.cols(); jold++) {

            const int jnew = oldToNew[jold];

            if (jnew < 0) continue;

            StiffnessCorrect(inew, jnew) = Stiffness(iold, jold);
        }
    }

    Stiffness = StiffnessCorrect;
    Rhs = RhsCorrect;
}