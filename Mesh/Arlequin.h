//------------------------------------------------------------------------------
//----------------------------------ARLEQUIN------------------------------------
//------------------------------------------------------------------------------

#ifndef ARLEQUIN_H
#define ARLEQUIN_H

#include <array>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include "DataTypes.h"

class CompMesh;
class GeoMesh;
class Element;
class MatrixType;

/// @brief Shape of the energy weight functions in the gluing zone
enum class ArlequinWeightType {
    kConstant,  ///< alpha_1 = 1/2 in the gluing elements, 1 - eps in the other local elements
    kLinear,    ///< alpha_1 grows linearly with the distance d to the gluing boundary, from 0 (gluing
                ///< boundary: alpha_0 = 1 is continuous) to 1 - eps at the inner boundary of the
                ///< gluing zone (the gluing elements: all nodes at d <= thickness), interpolated by
                ///< the linear (P1/Q1) functions of the vertices of the local elements
    kSmooth     ///< alpha_1 = (1 - eps) prod_f s(d_f / L), product over the planes f of the gluing
                ///< boundary of a C1 ramp s(t) = 3t^2 - 2t^3 (0 <= t <= 1, s = 1 for t >= 1) of the
                ///< distance d_f to the plane, L = the thickness of the gluing zone (ramp length); 1 - eps
                ///< in the local elements outside the gluing zone. Its gradient is continuous, so the
                ///< exact multiplier -grad(alpha_1) . grad(u) is continuous and has a square integrable
                ///< gradient, which the residual gradient stabilization needs (the gradient of the P1/Q1
                ///< interpolant of kLinear jumps across the elements in 2D/3D, except where the ramp is a
                ///< linear function). Needs a convex local model (the gluing boundary on its boundary)
};

/// @brief Discretization that gives the space of the Lagrange multipliers
enum class ArlequinMultiplierSpace {
    kLocal,     ///< the space of the local model on its gluing elements (default)
    kGlobal     ///< the space of the global model on its elements that intersect the gluing zone
                ///< (the coupling terms are integrated on the gluing zone only; an element that
                ///< barely intersects it gives multipliers of small support, badly conditioned)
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
/// models are glued in the gluing zone Omega_c (the local elements whose corners are at most a
/// given distance from the gluing boundary, the boundary of the local model):
///
///     a_0(alpha_0; u_0, v_0) + C(lambda, v_0) = l_0(alpha_0; v_0)
///     a_1(alpha_1; u_1, v_1) - C(lambda, v_1) = l_1(alpha_1; v_1)
///     C(mu, u_0 - u_1) - S(mu; lambda, u_0, u_1) = F_S(mu)
///
/// with the coupling operator C(mu, v) = int_Omega_c (k0 mu v + k1 grad(mu) . grad(v)) (L2 coupling:
/// k1 = 0; H1 coupling: k0, k1 > 0). The Lagrange multipliers are approximated in the space of the
/// local mesh on its gluing elements (default) or in the space of the global mesh on its elements
/// that intersect the gluing zone (ArlequinMultiplierSpace; same element type, order and
/// approximation as the chosen mesh). The gluing zone, and so the weights, are always defined by
/// the local mesh.
///
/// Any weak form that multiplies its energy (stiffness, residual, mass) by the weight function of
/// the integration points (IntPointData::fWeightFunction) can be used by the models, with any
/// number of state variables (all of them are coupled: Poisson, Elasticity2D/3D,
/// TransientElasticity2D with TransientAnalysis, ElasticityPositional2D with NonLinearAnalysis...).
/// A model may be a MixedCompMesh (e.g. MixedElasticity): only its first space (the primal
/// variable, e.g. the displacements) is coupled by the multipliers, the other ones (e.g. the
/// pressure) are only weighted. Both models must couple the same number of state variables.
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
///  - kResidualGradient: S - F_S = tau int_Omega_c grad(mu) . grad(r), with (element by element)
///        grad(r_1) = k0 grad(lambda) - k1 grad(Laplacian(lambda))
///                    + Hessian(u_1) grad(alpha_1) + Hessian(alpha_1) grad(u_1)
///    (and u_0 for r_0). Its multiplier block is the H1 seminorm of lambda for the L2 coupling
///    (Brezzi-Pitkaranta type), not symmetric for the H1 coupling (third derivatives of lambda).
/// tau = c h^2 for kGLS and tau = c h^4 for kResidualGradient (h: size of the multiplier element /
/// order): since |grad(mu)| ~ |mu|/h for the oscillating multipliers, both forms then have the same
/// strength; with tau = c h^2 the gradient form would perturb the gluing constraint by
/// tau |mu|_1 |u - u_h|_2 ~ h^p |mu|_0 and lose one order. Both are multiplied by
/// k0 h^2 / (k0 h^2 + k1) (1 for the L2 coupling): L(mu) ~ (k0 + k1/h^2) mu on the oscillating
/// multipliers, so without this factor the H1 coupling would be stabilized, and its constraint
/// perturbed, (l/h)^2 times more than the L2 coupling. The multiplier block becomes negative
/// (semi)definite, which circumvents the inf-sup condition between the multiplier space and the
/// global space (nested or non-matching meshes, where the L2 coupling gives oscillating
/// multipliers). Implemented for the Poisson problem (the analogous residual of elasticity is
/// L(lambda) + sigma(u_1) grad(alpha_1)). The derivatives of the stabilization are computed exactly
/// for polynomial shape functions on elements with an affine map (fit of the shape functions).
///
/// The weights are polynomials in each local element (alpha_1: P1/Q1 interpolation of the ramp on
/// the vertices of the local elements, constant per element, or the product of C1 cubic ramps of
/// the distances to the planes of the gluing boundary, see ArlequinWeightType; the ramps end at
/// the inner boundary of the gluing zone, which follows the local mesh), so every integral is exact on the
/// intersections of the local (and multiplier) elements with the global elements, which are
/// computed as intersections of convex polytopes (intervals, polygons, polyhedra). The meshes may be
/// non-matching, of any order, isoparametric or hierarchical. The degrees of freedom are those of
/// the connects (seqnum), so any number of functions per connect is supported:
///  - the coupling terms are integrated on the intersections of the local gluing elements with the
///    global elements (the pieces of each multiplier element in the gluing zone);
///  - the global elements that overlap the local model where alpha_1 is not constant (or only in
///    part) are integrated by a composite rule: the rule of the element with weight 1 plus the
///    rules of its intersections with the local elements with weight -alpha_1 (or only the latter,
///    with weight 1 - alpha_1, when the element is covered by the local model).
/// The intersections are integrated by tensor Gauss rules when they are boxes aligned with the axes
/// (e.g. structured quadrilaterals and hexahedra) and by collapsed (Duffy) Gauss rules on a
/// subdivision in simplices otherwise.
///
/// Dimensions 1, 2 and 3 (lines; triangles and quadrilaterals; tetrahedra and hexahedra) with
/// straight sides (the polytopes are made of the corner nodes) and planar faces; the mesh dimension
/// must be that of the space of the problem (x; x, y; x, y, z). The gluing boundary is the boundary
/// of the local mesh (or the boundary elements of given material ids), and the distance to it is the
/// distance to its facets (points, segments, triangles; quadrilateral facets split in two
/// triangles).
class Arlequin {
public:
    /// @brief Convex region of integration: an axis-aligned box, or a set of simplices (segments,
    /// triangles, tetrahedra: dim+1 points each)
    struct Cell {
        bool isBox = false;
        Eigen::Vector3d lo = Eigen::Vector3d::Zero(), hi = Eigen::Vector3d::Zero();
        std::vector<std::array<Eigen::Vector3d,4>> simplices;
        REAL measure = 0.;
    };

    /// @brief Intersection of a local element with a global element
    struct Piece {
        int global = -1;
        Cell cell;
    };

    /// @brief Arlequin model constructor
    /// @param meshvec global (meshvec[0]) and local (meshvec[1]) computational meshes, already built
    /// @param k0 L2 portion of the coupling operator
    /// @param k1 H1 portion of the coupling operator (0: L2 coupling)
    Arlequin(std::vector<CompMesh *> &meshvec, REAL k0, REAL k1);

    ~Arlequin();

    /// @brief Material ids of the elements of the local geometric mesh that define the gluing
    /// boundary (points in 1D, lines in 2D, surfaces in 3D). Without them, the whole boundary of the
    /// local mesh is used
    void SetGlueIds(const std::set<int> &glue){ fGlueMatID = glue; }

    /// @brief Thickness of the gluing zone (distance from the gluing boundary)
    void SetGlueZoneThickness(REAL val){ fGlueZoneThickness = val; }

    /// @brief Weight of the global model where the local model is active (alpha_0 = eps)
    void SetEpsilon(REAL val){ fEpsilon = val; }

    /// @brief Shape of the weight functions in the gluing zone
    void SetWeightType(ArlequinWeightType type){ fWeightType = type; }

    /// @brief Discretization of the Lagrange multipliers: space of the local model (default) or of
    /// the global model, restricted to the gluing zone (call before SetUp)
    void SetMultiplierSpace(ArlequinMultiplierSpace space){ fMultiplierSpace = space; }
    ArlequinMultiplierSpace MultiplierSpace() const { return fMultiplierSpace; }

    /// @brief Stabilization of the Lagrange multipliers, tau = coef h^2 (kGLS) or coef h^4
    /// (kResidualGradient), times k0 h^2 / (k0 h^2 + k1)
    /// @param type kNone, kGLS (tau int L(mu) r) or kResidualGradient (tau int grad(mu) . grad(r))
    /// @param residual residual r of the local model, of the global model or their average
    void SetStabilization(ArlequinStabilization type, REAL coef = 1., ArlequinResidual residual = ArlequinResidual::kLocal){
        fStabilization = type;
        fStabCoef = coef;
        fStabResidual = residual;
    }

    /// @brief Power q of h in the stabilization parameter of the residual gradient form,
    /// tau = c h^q (default 4; 2 is the power of the GLS form, which loses one order, see above)
    void SetResidualGradientPower(int q){ fGradTauPower = q; }

    /// @brief GLS stabilization with the residual of the local model (stab) or none
    void SetStabilization(bool stab, REAL coef = 1.){
        SetStabilization(stab ? ArlequinStabilization::kGLS : ArlequinStabilization::kNone, coef);
    }

    /// @brief Builds the gluing zone, the Lagrange multiplier mesh (meshvec[2]), the weight
    /// functions, the intersections of the local and global elements and the integration rules of
    /// both models
    void SetUp();

    /// @brief Mesh vector: global, local and Lagrange multiplier meshes
    std::vector<CompMesh *> &MeshVec(){ return fMeshVector; }

    /// @brief Adds the coupling (and stabilization) contributions to the global system, written
    /// for the increment of the solution, K dU = R (R = F - K(U) U, residual at the current
    /// solution of the connects: Newton iterations), or for the solution itself, K U = F (linear
    /// analyses, whose solution replaces the one of the connects: the coupling has no right hand
    /// side, so it does not depend on the solution of a previous solve, e.g. of a time step)
    /// @param mat global matrix and right hand side
    /// @param start starting equations of the global, local and multiplier meshes
    /// @param matrix add the tangent matrix
    /// @param rhs add the residual
    /// @param incremental system written for the increment of the solution
    void AssembleCoupling(MatrixType *mat, const int start[3], bool matrix, bool rhs, bool incremental = true);

    /// @brief Weight function alpha_0 of the global model at the point x
    REAL GlobalWeight(const VecDouble &x);

    /// @brief Weight function alpha_1 of the local model at the point x (0 outside the local model)
    REAL LocalWeight(const VecDouble &x);

    /// @brief Gradient of alpha_1 at the point x of the local model (3 components; 0 outside it)
    VecDouble LocalWeightGradient(const VecDouble &x);

    /// @brief Errors of the Arlequin solution (the coupled field: all its components) with respect
    /// to an exact solution: {L2, H1 seminorm} of the Arlequin solution (u_0 outside the local model,
    /// u_1 in the local model), {L2, H1 seminorm} of u_0 on its part outside the local model, {L2, H1
    /// seminorm} of u_1 in the local model, L2 norm of the gap u_0 - u_1 in the gluing zone.
    /// exact(x, u, du) gives u[k] and du(d, k) = du_k / dx_d (the convention of the Poisson weak
    /// form; the elasticity weak forms use the transpose)
    VecDouble ComputeError(const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact);

    /// @brief L2 norm of lambda - lambdaExact in the gluing zone
    REAL MultiplierError(const std::function<REAL(const VecDouble &)> &lambdaExact);

    /// @brief Prints the results of the global, local and multiplier models:
    ///  - prefix_global0.vtu, prefix_local0.vtu: Poisson: Solution, Derivative (and ExactSolution,
    ///    ExactDerivative if exact is given); elasticity weak forms: Displacement (and
    ///    ExactDisplacement if the weak form has the exact solution), MixedElasticity also Pressure
    ///    (and ExactPressure);
    ///  - prefix_multiplier0.vtu: scalar multipliers: Multiplier, MultiplierDerivative (and
    ///    ExactMultiplier, MultiplierError if lambdaExact is given); vector multipliers: Multiplier;
    ///  - prefix.dat (1D only): npts+1 equally spaced points per element of each model, for plotting
    ///    (the .vtu files hold only the values at the geometric nodes, which miss the interior of
    ///    hierarchical elements of order >= 2). One block per model (gnuplot index 0: u_0, 1: u_1,
    ///    2: lambda), columns: x, value, derivative, weight of the model (alpha_0, alpha_1; alpha_1 for
    ///    lambda), exact value and exact derivative (0 if unknown; for lambda, exact derivative = 0)
    /// @param exact exact solution of the Poisson problem (optional)
    /// @param lambdaExact exact multiplier (optional)
    void PrintResults(const std::string &prefix,
                      const std::function<void(const VecDouble &, VecDouble &, MatrixDouble &)> &exact = nullptr,
                      const std::function<REAL(const VecDouble &)> &lambdaExact = nullptr, int npts = 10);

    /// @brief Number of local gluing elements, of multiplier elements and of intersections of the
    /// gluing elements with the global elements
    int NGluingElements() const { return static_cast<int>(fGluingElements.size()); }
    int NMultiplierElements() const { return static_cast<int>(fMultiplierSource.size()); }
    int NIntersections() const;

    /// @brief Inverse map of an element (Newton iterations): parametric coordinates of the point x;
    /// true if x lies in the element (up to a tolerance)
    static bool InverseMap(Element *el, const VecDouble &x, VecDouble &xi);

private:
    std::vector<CompMesh *> fMeshVector;
    /// Meshes of the coupled field of the global and local models: the meshes themselves, or the
    /// first space (the primal variable, e.g. the displacements) of a MixedCompMesh, whose elements
    /// are the first sub-elements of the mixed elements (same indices). The other spaces (e.g. the
    /// pressure) are not coupled; the weights and integration rules are those of the mixed elements
    CompMesh *fPrimal[2] = {nullptr, nullptr};
    GeoMesh *fMultiplierGeoMesh = nullptr;

    // coupling operator, weights and stabilization
    REAL fK0 = 1.;
    REAL fK1 = 0.;
    REAL fGlueZoneThickness = 0.;
    REAL fRampLength = 0.;      // distance where the ramp of alpha_1 ends (inner boundary of the gluing zone)
    REAL fEpsilon = 1.e-3;
    ArlequinWeightType fWeightType = ArlequinWeightType::kConstant;
    ArlequinMultiplierSpace fMultiplierSpace = ArlequinMultiplierSpace::kLocal;
    ArlequinStabilization fStabilization = ArlequinStabilization::kNone;
    ArlequinResidual fStabResidual = ArlequinResidual::kLocal;
    REAL fStabCoef = 1.;
    int fGradTauPower = 4;
    std::set<int> fGlueMatID;

    // geometry
    int fDim = 1;
    std::vector<std::vector<Eigen::Vector3d>> fGlueFacets;       // corners of the facets of the gluing boundary
    std::vector<std::pair<Eigen::Vector3d,REAL>> fGluePlanes;   // planes n . x = c of the gluing facets (n inward, kSmooth)
    std::vector<int> fGluingElements;                           // local elements of the gluing zone
    std::vector<char> fIsGluing;                                // whether each local element is a gluing element
    std::vector<int> fMultiplierSource;                         // local or global element of each multiplier element
    std::vector<REAL> fVertexWeight;                            // alpha_1 at the nodes of the local geometric mesh
    std::vector<std::vector<Piece>> fLocalPieces;               // intersections of each local element with the global ones
    std::vector<std::vector<std::pair<int,int>>> fGlobalPieces; // (local element, piece) of each global element
    std::vector<std::array<Eigen::Vector3d,2>> fBox[2];         // bounding boxes of the global and local elements

    /// @brief Volume elements of a mesh (dimension of the mesh)
    std::vector<int> VolumeElements(int imesh);

    /// @brief Distance of x to the gluing boundary
    REAL GlueDistance(const VecDouble &x);

    /// @brief Smooth weight alpha_1 (kSmooth) at the point x, its gradient and Hessian (optional)
    REAL SmoothWeight(const Eigen::Vector3d &x, Eigen::Vector3d *grad, Eigen::Matrix3d *hess) const;

    /// @brief Planes of the gluing facets (kSmooth)
    void ComputeGluePlanes();

    /// @brief Element of the local mesh containing x (-1 if none)
    int LocateLocal(const VecDouble &x, VecDouble *xi = nullptr);

    /// @brief alpha_1 of the ramp as a function of the distance to the gluing boundary
    REAL RampWeight(REAL d);

    /// @brief alpha_1 in the local element iel at the parametric point xi, its gradient and its
    /// Hessian (spatial, 3 x 3; optional)
    REAL LocalWeightInElement(int iel, const VecDouble &xi, Eigen::Vector3d *grad = nullptr, Eigen::Matrix3d *hess = nullptr);

    /// @brief Whether alpha_1 is constant in the local element iel (and its value)
    bool ConstantLocalWeight(int iel, REAL &value);

    /// @brief Integration pieces of the multiplier element im in the gluing zone: (local gluing
    /// element, global element, intersection cell)
    std::vector<std::tuple<int,int,const Cell *>> MultiplierPieces(int im) const;

    void ComputeGlueBoundary();
    void SelectGluingElements();
    void BuildMultiplierMesh();
    void ComputeVertexWeights();
    void ComputeIntersections();
    void SetWeightFunctions();
};


#endif
