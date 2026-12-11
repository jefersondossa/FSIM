#ifndef MEFGGlobalLocalTools_H
#define MEFGGlobalLocalTools_H

#include <set>
#include <map>
#include "Element.h"
#include "CompMesh.h"
#include "GlobalLocalEnrichment.h"
#include "MixedGlobalLocalEnrichment.h"

class CompMesh;
class Element;

namespace MEFGGlobalLocalTools{

    void LocalToGlobalCorrespondence(CompMesh *cmeshG, CompMesh *cmeshL, 
                                     std::map<int,int> &globalElementCorrespondence, 
                                     std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                     int overlappingRegion, int overlappingNHDirichletBoundary = -1);
    
    
    void LocalToGlobalCorrespondenceBoundary(CompMesh *cmeshG, CompMesh *cmeshL,
                                           std::map<int,int> &globalElementCorrespondence,
                                           std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                           int overlappingNHNeumannBoundary = -1);

    /** @brief Automatically selects the global connects to be enriched.
     *
     * Works on the global DISPLACEMENT mesh (the CompMesh itself for the
     * displacement formulation, MixedCompMesh::MeshVector()[0] for the mixed one),
     * with isoparametric elements (one connect per geometric node).
     *
     * Candidates are the connects of the domain elements of the overlapping region
     * (material overlappingRegion) that
     *   - do not belong to any other domain element (otherwise the enrichment
     *     function uL would be needed outside the local domain), and
     *   - do not belong to any element whose material is in dirichletMaterials
     *     (an enriched DOF would release the prescribed displacement).
     *
     * nLayers > 0 : topological enrichment. Only the connects of the overlapping
     *               elements within nLayers element layers around the geometric
     *               node closest to singularPoint are kept (nLayers = 1: elements
     *               that contain that node).
     * nLayers <= 0: geometric enrichment, all candidates are kept.
     *
     * The selected connects are inserted in enrichedConnects with value -1 (the
     * enriched connect index is assigned later by CreateEnrichedModel /
     * CreateMixedEnrichedModel). Returns the number of selected connects.
    */
    int SelectEnrichedConnects(CompMesh *dispMeshG, int overlappingRegion,
                               const std::set<int> &dirichletMaterials,
                               const VecDouble &singularPoint, int nLayers,
                               std::map<int,int> &enrichedConnects);

    /** @brief Selects the global connects to be enriched leaving a buffer zone.
     *
     * The buffer zone is the part of the overlapping region (material
     * overlappingRegion) closer than bufferThickness to the boundary between the
     * local and the global models, i.e. the local elements of material
     * interfaceMaterial (Dirichlet boundary of the local model). No enrichment
     * function has support in the buffer zone.
     *
     * An overlapping element is a "core" element when all its geometric nodes are at
     * a distance >= bufferThickness from the interface. Only connects whose
     * elements are all core elements are enriched; connects of elements outside the
     * overlapping region or of materials in dirichletMaterials are never enriched.
     * Since the enrichment is defined element by element, the buffer actually
     * obtained is bufferThickness rounded up to whole global elements: it is
     * returned in effectiveBuffer (minimum distance from the support of the
     * enrichment to the interface; NaN when nothing is enriched).
     * bufferThickness <= 0 enriches every candidate connect (same as
     * SelectEnrichedConnects with nLayers <= 0).
     *
     * The interface elements are taken as straight segments between their two
     * corner nodes. Works on the global DISPLACEMENT mesh (isoparametric
     * elements). Returns the number of selected connects.
    */
    int SelectEnrichedConnectsBuffer(CompMesh *dispMeshG, int overlappingRegion,
                                     const std::set<int> &dirichletMaterials,
                                     CompMesh *cmeshL, int interfaceMaterial,
                                     REAL bufferThickness,
                                     std::map<int,int> &enrichedConnects,
                                     REAL &effectiveBuffer);

    void CreateEnrichedModel(CompMesh *cmeshG, CompMesh *cmeshL,
                            std::map<int,int> &globalElementCorrespondence, 
                            std::map<int, MatrixDouble> &globalNodeCorrespondence,
                            std::map<int,int> &enrichedConnects,
                            int overlappingNHNeumannBoundary,
                            GlobalLocalEnrichment *globalLocal);

    void CreateMixedEnrichedModel(CompMesh *cmeshG, CompMesh *cmeshL, 
                                std::map<int,int> &globalElementCorrespondence, 
                                std::map<int, MatrixDouble> &globalNodeCorrespondence,
                                std::map<int,int> &enrichedConnects,
                                int overlappingNHNeumannBoundary,
                                MixedGlobalLocalEnrichment *globalLocal);
};


#endif