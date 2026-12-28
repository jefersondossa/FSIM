//------------------------------------------------------------------------------
//----------------------------------ARLEQUIN------------------------------------
//------------------------------------------------------------------------------

#ifndef ARLEQUIN_H
#define ARLEQUIN_H

#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "DataTypes.h"

class CompMesh;
class GeoMesh;
class Element;
class MatrixType;

/// @brief Shape of the energy weight functions in the gluing zone
enum class ArlequinWeightType {
    kConstant,  ///< alpha_1 = 1/2 in the gluing zone
    kLinear     ///< alpha_1 grows linearly from 0 (boundary of the local model: alpha_0 = 1 is continuous)
                ///< to 1 - eps (end of the gluing zone)
};

/// @brief Stabilization of the Lagrange multipliers (see Arlequin)
enum class ArlequinStabilization {
    kNone,
    kGLS,               ///< tau int L(mu) r               (Galerkin least squares)
    kResidualGradient   ///< tau int grad(mu) . grad(r)    (gradient of the residual)
};

/// @brief Residuals used by the stabilization of the Lagrange multipliers
enum class ArlequinResidual {
    kLocal,     ///< residual of the local model, r_1
    kGlobal,    ///< residual of the global model, r_0
    kBoth       ///< average (r_0 + r_1)/2
};

/// @brief Arlequin model with two overlapping meshes (Ben Dhia): a global model (mesh 0) and a local
/// model (mesh 1, superposed to a part of the global one), glued by Lagrange multipliers (mesh 2).
///
/// The energies of the models are weighted by alpha_0 + alpha_1 = 1 (alpha_0 = 1 outside the local
/// model, alpha_1 = 1 - eps in the local model beyond the gluing zone, alpha_0 = eps there). The
/// models are glued in the gluing zone Omega_c (the local elements whose nodes are at most a given
/// distance from the gluing boundary, the boundary of the local model):
///
///     a_0(alpha_0; u_0, v_0) + C(lambda, v_0) = l_0(alpha_0; v_0)
///     a_1(alpha_1; u_1, v_1) - C(lambda, v_1) = l_1(alpha_1; v_1)
///     C(mu, u_0 - u_1) - S(mu; lambda, u_1)   = F_S(mu)
///
/// with the coupling operator C(mu, v) = int_Omega_c (k0 mu v + k1 grad(mu) . grad(v)) (L2 coupling:
/// k1 = 0; H1 coupling: k0, k1 > 0). The Lagrange multipliers are approximated in the space of the
/// local mesh restricted to the gluing zone (same element type, order and approximation).
///
/// Optional residual-based stabilization of the multipliers, consistent (the residuals vanish for
/// the exact solution). The strong forms of the equations of the models in the gluing zone are,
/// with L(mu) = k0 mu - k1 Laplacian(mu),
///     local:   L(lambda) + div(alpha_1 grad(u_1)) + alpha_1 f = 0
///     global: -L(lambda) + div(alpha_0 grad(u_0)) + alpha_0 f = 0.
/// Since div(alpha grad(u)) + alpha f = grad(alpha) . grad(u) + alpha (Laplacian(u) + f) and the
/// last term is the residual of the Poisson equation itself, the stabilization uses the residuals
///     r_1 = L(lambda) + grad(alpha_1) . grad(u_1)
///     r_0 = L(lambda) - grad(alpha_0) . grad(u_0) = L(lambda) + grad(alpha_1) . grad(u_0),
/// consistent for any order (the full residuals are not consistent for linear elements, whose
/// Laplacian vanishes), and r_1, r_0 or (r_0 + r_1)/2 (ArlequinResidual). Two forms:
///  - kGLS (Galerkin least squares, Barbosa and Hughes type): S - F_S = tau int_Omega_c L(mu) r;
///  - kResidualGradient: S - F_S = tau int_Omega_c grad(mu) . grad(r), with
///        grad(r_1) = k0 grad(lambda) - k1 grad(Laplacian(lambda)) + grad(grad(u_1)) grad(alpha_1)
///    (and u_0 for r_0; the weights are piecewise linear, Hessian(alpha_1) = 0). Its multiplier block
///    is the H1 seminorm of lambda for the L2 coupling (Brezzi-Pitkaranta type), not symmetric for
///    the H1 coupling (third derivatives of lambda).
/// tau = c h^2 for kGLS and tau = c h^4 for kResidualGradient (h: length of the multiplier element /
/// order): since |grad(mu)| ~ |mu|/h for the oscillating multipliers, both forms then have the same
/// strength; with tau = c h^2 the gradient form would perturb the gluing constraint by
/// tau |mu|_1 |u - u_h|_2 ~ h^p |mu|_0 and lose one order. The multiplier block becomes negative
/// (semi)definite, which circumvents the inf-sup condition between the multiplier space and the
/// global space (nested or non-matching meshes, where the L2 coupling gives oscillating
/// multipliers). The terms of r_0 are integrated on the intersections with the global elements.
/// Implemented for the Poisson problem (the analogous residual of elasticity is
/// L(lambda) + sigma(u_1) grad(alpha_1)). The derivatives of the kResidualGradient form are
/// computed exactly for polynomial shape functions on straight elements with an affine map.
///
/// The coupling terms with the global model are integrated exactly on the intersections of the
/// multiplier elements with the global elements, so the meshes may be non-matching, of any order,
/// isoparametric or hierarchical. The degrees of freedom are those of the connects (seqnum), so any
/// number of functions per connect is supported.
///
/// Current implementation: one dimensional meshes (the geometric operations — point location,
/// intersections, distance to the gluing boundary — are those of intervals).
class Arlequin {
public:
    /// @brief Arlequin model constructor
    /// @param meshvec global (meshvec[0]) and local (meshvec[1]) computational meshes, already built
    /// @param k0 L2 portion of the coupling operator
    /// @param k1 H1 portion of the coupling operator (0: L2 coupling)
    Arlequin(std::vector<CompMesh *> &meshvec, REAL k0, REAL k1);

    ~Arlequin();

    /// @brief Material ids of the elements of the local geometric mesh that define the gluing
    /// boundary (points in 1D). Without them, the whole boundary of the local mesh is used
    void SetGlueIds(const std::set<int> &glue){ fGlueMatID = glue; }

    /// @brief Thickness of the gluing zone (distance from the gluing boundary)
    void SetGlueZoneThickness(REAL val){ fGlueZoneThickness = val; }

    /// @brief Weight of the global model where the local model is active (alpha_0 = eps)
    void SetEpsilon(REAL val){ fEpsilon = val; }

    /// @brief Shape of the weight functions in the gluing zone
    void SetWeightType(ArlequinWeightType type){ fWeightType = type; }

    /// @brief Stabilization of the Lagrange multipliers, tau = coef h^2 (kGLS) or coef h^4
    /// (kResidualGradient)
    /// @param type kNone, kGLS (tau int L(mu) r) or kResidualGradient (tau int grad(mu) . grad(r))
    /// @param residual residual r of the local model, of the global model or their average
    void SetStabilization(ArlequinStabilization type, REAL coef = 1., ArlequinResidual residual = ArlequinResidual::kLocal){
        fStabilization = type;
        fStabCoef = coef;
        fStabResidual = residual;
    }

    /// @brief GLS stabilization with the residual of the local model (stab) or none
    void SetStabilization(bool stab, REAL coef = 1.){
        SetStabilization(stab ? ArlequinStabilization::kGLS : ArlequinStabilization::kNone, coef);
    }

    /// @brief Builds the gluing zone, the Lagrange multiplier mesh (meshvec[2]), the weight
    /// functions of the integration points of both models and the intersections
    void SetUp();

    /// @brief Mesh vector: global, local and Lagrange multiplier meshes
    std::vector<CompMesh *> &MeshVec(){ return fMeshVector; }

    /// @brief Adds the coupling (and stabilization) contributions to the global system
    /// K dU = R (R = F - K(U) U, residual at the current solution of the connects)
    /// @param mat global matrix and right hand side
    /// @param start starting equations of the global, local and multiplier meshes
    /// @param matrix add the tangent matrix
    /// @param rhs add the residual
    void AssembleCoupling(MatrixType *mat, const int start[3], bool matrix, bool rhs);

    /// @brief Weight function alpha_0 of the global model at the point x
    REAL GlobalWeight(const VecDouble &x);

    /// @brief Weight function alpha_1 of the local model at the point x (0 outside the local model)
    REAL LocalWeight(const VecDouble &x);

    /// @brief Derivative of alpha_1 at the point x of the local model (spatial gradient, 3 components)
    VecDouble LocalWeightGradient(const VecDouble &x);

    /// @brief Errors of the Arlequin solution with respect to the exact solution of the Poisson
    /// problem: {L2, H1 seminorm} of the Arlequin solution (u_0 outside the local model, u_1 in the
    /// local model), {L2, H1 seminorm} of u_0 on its part outside the local model, {L2, H1 seminorm}
    /// of u_1 in the local model, L2 norm of the gap u_0 - u_1 in the gluing zone
    VecDouble ComputeError(const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact);

    /// @brief L2 norm of lambda - lambdaExact in the gluing zone
    REAL MultiplierError(const std::function<REAL(const VecDouble &)> &lambdaExact);

    /// @brief Prints the results of the global, local and multiplier models:
    ///  - prefix_global0.vtu, prefix_local0.vtu: Solution, Derivative (and ExactSolution,
    ///    ExactDerivative if the Poisson weak forms have the exact solution);
    ///  - prefix_multiplier0.vtu: Multiplier, MultiplierDerivative (and ExactMultiplier,
    ///    MultiplierError if lambdaExact is given);
    ///  - prefix.dat: npts+1 equally spaced points per element of each model, for plotting (the .vtu
    ///    files hold only the values at the geometric nodes, which miss the interior of hierarchical
    ///    elements of order >= 2). One block per model (gnuplot index 0: u_0, 1: u_1, 2: lambda),
    ///    columns: x, value, derivative, weight of the model (alpha_0, alpha_1; alpha_1 for lambda),
    ///    exact value and exact derivative (0 if unknown; for lambda, exact derivative = 0)
    /// @param exact exact solution of the Poisson problem (optional)
    /// @param lambdaExact exact multiplier (optional)
    void PrintResults(const std::string &prefix,
                      const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact = nullptr,
                      const std::function<REAL(const VecDouble &)> &lambdaExact = nullptr, int npts = 10);

    /// @brief Number of multiplier elements and of intersections with the global elements
    int NGluingElements() const { return static_cast<int>(fMultiplierToLocal.size()); }
    int NIntersections() const;

    /// @brief Inverse map of an element: parametric coordinates of the point x; true if x lies in
    /// the element (up to a tolerance)
    static bool InverseMap(Element *el, const VecDouble &x, VecDouble &xi);

private:
    std::vector<CompMesh *> fMeshVector;
    GeoMesh *fMultiplierGeoMesh = nullptr;

    // coupling operator, weights and stabilization
    REAL fK0 = 1.;
    REAL fK1 = 0.;
    REAL fGlueZoneThickness = 0.;
    REAL fEpsilon = 1.e-3;
    ArlequinWeightType fWeightType = ArlequinWeightType::kConstant;
    ArlequinStabilization fStabilization = ArlequinStabilization::kNone;
    ArlequinResidual fStabResidual = ArlequinResidual::kLocal;
    REAL fStabCoef = 1.;
    std::set<int> fGlueMatID;

    // geometry
    std::vector<VecDouble> fGlueBoundary;         // points of the gluing boundary
    std::vector<int> fMultiplierToLocal;          // local element of each multiplier element
    std::vector<std::vector<int>> fIntersections; // global elements intersecting each multiplier element
    std::vector<std::pair<REAL,REAL>> fBox[2];    // element intervals of the global and local meshes

    /// @brief Volume elements of a mesh (dimension of the mesh)
    std::vector<int> VolumeElements(int imesh);

    /// @brief Element interval (1D bounding box)
    std::pair<REAL,REAL> ElementBox(Element *el);

    /// @brief Distance of x to the gluing boundary (and the derivative of the distance)
    REAL GlueDistance(const VecDouble &x, REAL *dddx = nullptr);

    /// @brief Element of the local mesh containing x (-1 if none)
    int LocateLocal(const VecDouble &x, VecDouble *xi = nullptr);

    /// @brief alpha_1 as a function of the distance to the gluing boundary (and its derivative)
    REAL LocalWeightOfDistance(REAL d, REAL *dad = nullptr);

    void ComputeGlueBoundary();
    void BuildMultiplierMesh();
    void SetWeightFunctions();
    void ComputeIntersections();
};


#endif
