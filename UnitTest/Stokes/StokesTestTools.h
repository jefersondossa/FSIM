#ifndef STOKES_TEST_TOOLS_H
#define STOKES_TEST_TOOLS_H

// Common setup of the Stokes and Navier-Stokes convergence tests (testStokes, testNavierStokes):
// geometry and physical tags, boundary conditions, Taylor-Hood and equal order meshes, and the
// printing of the error tables.
//
// Boundary conditions: u = 0 on the side x = 0 and the exact traction (mu (grad u + grad u^T)
// - p I) n on the other sides. With the traction prescribed the pressure is fully determined,
// and no element can have all its vertices on the (planar) Dirichlet boundary: P2/P1
// tetrahedra with all vertices on a Dirichlet boundary violate the stability condition of the
// Taylor-Hood pair (spurious pressures), and the structured tetrahedral meshes of cubo.geo have
// many of them at the edges and corners when the velocity is prescribed on the whole boundary.

#include <GmshTools.h>
#include <L2Projection.h>
#include <MixedCompMesh.h>
#include "PoissonConvergenceTools.h"
#include <functional>
#include <iomanip>
#include <string>

namespace StokesTest {

/// Side of the domain with a prescribed traction: physical tag and outward normal
struct TractionSide {
    int id;
    REAL normal[3];
};

/// Geometry and physical tags of the test (placa.geo or cubo.geo)
struct StokesProblem {
    int dim;
    std::string geo;
    std::string flagName;               // geo constant that selects quadrilaterals/hexahedra
    int domainId;
    int dirichletId;                    // side x = 0: u = 0
    std::vector<TractionSide> traction; // other sides: exact traction
};
inline const StokesProblem kProblem2D = {2, "placa.geo", "quad", 6, 12,
                                         {{9, {0,-1,0}}, {10, {1,0,0}}, {11, {0,1,0}}}};
inline const StokesProblem kProblem3D = {3, "cubo.geo", "hexa", 14, 21,
                                         {{22, {1,0,0}}, {23, {0,-1,0}}, {24, {0,1,0}}, {25, {0,0,-1}}, {26, {0,0,1}}}};

/// Exact traction t(x) on a side with outward normal n
using TractionFunction = std::function<void (const VecDouble &x, const REAL *n, VecDouble &t)>;

/// Linear mesh of the unit square/cube (triangles/tetrahedra or quadrilaterals/hexahedra) with ndiv divisions
inline GeoMesh *ReadMesh(const StokesProblem &pb, bool tensor, int ndiv){
    std::string mesh = PoissonConvergence::GenerateMesh(pb.geo, pb.dim, 1, ndiv, pb.flagName, tensor ? 1 : 0);
    GeoMesh *gmesh = new GeoMesh();
    GmshTools::Read(*gmesh, mesh);
    return gmesh;
}

/// Boundary condition with the exact traction on the side (nstate = dim for the velocity
/// space, dim+1 for the equal order space: the pressure component of the traction is zero)
inline L2Projection *TractionBC(const StokesProblem &pb, const TractionSide &side, int nstate, const TractionFunction &traction){
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    L2Projection *bc = new L2Projection(side.id, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2);
    const std::vector<REAL> n(side.normal, side.normal+3);
    bc->SetForcingFunction([traction, n](const VecDouble &x, VecDouble &t){
        t.setZero();
        traction(x, n.data(), t);
    });
    return bc;
}

/// Velocity (order 2) or pressure (order 1) space of the Taylor-Hood pair.
/// Both meshes must hold the same elements, because the mixed mesh pairs them by index.
inline CompMesh *CreateTaylorHoodSpace(GeoMesh *gmesh, const StokesProblem &pb, bool pressure, const TractionFunction &traction){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->Dimension() = pb.dim;
    cmesh->SetDefaultOrder(pressure ? 1 : 2);

    const int nstate = pressure ? 1 : pb.dim;
    cmesh->InsertMaterial(new WeakForm(pb.domainId, nstate));

    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble val2(nstate);
    val2.setZero();
    if (pressure){
        // no condition on the pressure: the homogeneous Neumann condition contributes nothing,
        // it only keeps the boundary elements in the mesh
        cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2));
        for (const TractionSide &side : pb.traction){
            cmesh->InsertMaterial(new L2Projection(side.id, pb.dim-1, BoundaryConditionType::kNeumann, val1, val2));
        }
    } else {
        cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kDirichlet, val1, val2));
        for (const TractionSide &side : pb.traction) cmesh->InsertMaterial(TractionBC(pb, side, nstate, traction));
    }

    cmesh->AutoBuild();
    return cmesh;
}

/// Taylor-Hood mixed mesh (P2/P1 or Q2/Q1, hierarchical shape functions on a linear mesh)
/// with the mixed weak form mat
inline MixedCompMesh *CreateTaylorHoodMesh(GeoMesh *gmesh, const StokesProblem &pb, WeakForm *mat, const TractionFunction &traction){
    std::vector<CompMesh *> meshvector = {CreateTaylorHoodSpace(gmesh, pb, false, traction),
                                          CreateTaylorHoodSpace(gmesh, pb, true, traction)};
    MixedCompMesh *cmesh = new MixedCompMesh(meshvector);
    cmesh->Dimension() = pb.dim;
    cmesh->InsertMaterial(mat);
    cmesh->AutoBuild();
    return cmesh;
}

/// Equal order mesh (default linear) with state variables (velocity, pressure) and the
/// stabilized weak form mat
inline CompMesh *CreateEqualOrderMesh(GeoMesh *gmesh, const StokesProblem &pb, WeakForm *mat, const TractionFunction &traction,
                                      int order = 1){
    // linear: isoparametric; higher orders: hierarchical shape functions on the linear mesh
    CompMesh *cmesh = new CompMesh(gmesh, order == 1 ? ApproxType::EIsoparametric : ApproxType::EHierarquic);
    cmesh->Dimension() = pb.dim;
    cmesh->SetDefaultOrder(order);
    cmesh->InsertMaterial(mat);

    // the directional condition constrains only the velocity components flagged in val2
    const int nstate = pb.dim + 1;
    MatrixDouble val1(nstate,nstate);
    val1.setZero();
    VecDouble velocityMask(nstate);
    velocityMask.setOnes();
    velocityMask[pb.dim] = 0.;
    cmesh->InsertMaterial(new L2Projection(pb.dirichletId, pb.dim-1, BoundaryConditionType::kDirectionalHomogeneousDirichlet, val1, velocityMask));
    for (const TractionSide &side : pb.traction) cmesh->InsertMaterial(TractionBC(pb, side, nstate, traction));
    cmesh->AutoBuild();
    return cmesh;
}

inline std::string ElementName(int dim, bool tensor, int uOrder, int pOrder){
    const std::string pair = (tensor ? "Q" : "P") + std::to_string(uOrder) + "/" + (tensor ? "Q" : "P") + std::to_string(pOrder);
    const std::string shape = dim == 2 ? (tensor ? "quadrilateral" : "triangle") : (tensor ? "hexahedron" : "tetrahedron");
    return pair + " " + shape;
}

inline void PrintPressure(const std::vector<double> &h, const std::vector<double> &errP){
    std::vector<double> rP = PoissonConvergence::Rates(h, errP);
    std::cout << "  pressure L2 error:";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << "  " << std::scientific << std::setprecision(4) << errP[i];
        if (i > 0) std::cout << " (" << std::fixed << std::setprecision(3) << rP[i-1] << ")";
    }
    std::cout << std::defaultfloat << "\n";
}

/// Table of the velocity (L2, H1) and pressure (L2) errors and rates
inline void PrintTable(const std::string &title, const std::vector<double> &h, const std::vector<double> &errU,
                       const std::vector<double> &errH1, const std::vector<double> &errP){
    std::vector<double> rU = PoissonConvergence::Rates(h, errU);
    std::vector<double> rH1 = PoissonConvergence::Rates(h, errH1);
    std::vector<double> rP = PoissonConvergence::Rates(h, errP);
    std::cout << "\n" << title << "\n"
              << std::setw(12) << "h" << std::setw(14) << "u L2" << std::setw(8) << "rate"
              << std::setw(14) << "u H1" << std::setw(8) << "rate"
              << std::setw(14) << "p L2" << std::setw(8) << "rate" << "\n";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << std::scientific << std::setprecision(4) << std::setw(12) << h[i];
        const double e[3] = {errU[i], errH1[i], errP[i]};
        const double r[3] = {i ? rU[i-1] : 0., i ? rH1[i-1] : 0., i ? rP[i-1] : 0.};
        for (int k = 0; k < 3; k++){
            std::cout << std::scientific << std::setprecision(4) << std::setw(14) << e[k];
            if (i > 0) std::cout << std::fixed << std::setprecision(3) << std::setw(8) << r[k];
            else       std::cout << std::setw(8) << "-";
        }
        std::cout << "\n";
    }
    std::cout << std::defaultfloat;
}

} // namespace StokesTest

#endif
