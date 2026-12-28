#include "ArlequinTestTools.h"

// Arlequin method in 2D (see ArlequinTestTools.h): quadrilaterals and triangles, hierarchical and
// isoparametric elements, coincident and non-matching meshes, L2 and H1 couplings, with and without
// stabilization, smooth weights (and linear weights without the residual gradient stabilization).
// Results of the finest mesh of each case in results_testArlequin2D/.

using namespace ArlequinTest;

namespace {
const Coupling kL2{false}, kH1{true};
const Coupling kL2GLS{false, ArlequinStabilization::kGLS, ArlequinResidual::kLocal};
const Coupling kL2Grad{false, ArlequinStabilization::kResidualGradient, ArlequinResidual::kBoth};
const Coupling kH1GLS{true, ArlequinStabilization::kGLS, ArlequinResidual::kGlobal};
const Coupling kH1Grad{true, ArlequinStabilization::kResidualGradient, ArlequinResidual::kLocal};
}

TEST_CASE("Arlequin2D_Quadrilaterals_Hierarchical","[Arlequin][2D]")
{
    for (int order : {1, 2, 3}){
        for (bool matching : {true, false}){
            for (const Coupling &cp : {kL2, kH1, kL2GLS, kL2Grad, kH1Grad}) CheckRates(Case{2, false, order, true, matching, cp}, 3, 0.3);
        }
    }
}

TEST_CASE("Arlequin2D_Quadrilaterals_Isoparametric","[Arlequin][2D]")
{
    for (int order : {1, 2}){
        for (bool matching : {true, false}){
            for (const Coupling &cp : {kL2, kH1GLS, kL2Grad}) CheckRates(Case{2, false, order, false, matching, cp}, 3, 0.3);
        }
    }
}

TEST_CASE("Arlequin2D_Triangles","[Arlequin][2D]")
{
    for (int order : {1, 2}){
        for (bool hierarchical : {true, false}){
            for (bool matching : {true, false}){
                for (const Coupling &cp : {kL2, kL2GLS, kL2Grad}) CheckRates(Case{2, true, order, hierarchical, matching, cp}, 3, 0.3);
            }
        }
    }
}

TEST_CASE("Arlequin2D_LinearWeights","[Arlequin][2D]")
{
    // P1/Q1 weights: the exact multiplier is discontinuous across the elements; the rates of the
    // primal fields are still optimal up to order 2 without the residual gradient stabilization
    for (int order : {1, 2}){
        for (bool matching : {true, false}){
            for (const Coupling &cp : {kL2, kH1, kL2GLS})
                CheckRates(Case{2, false, order, true, matching, cp, ArlequinWeightType::kLinear}, 3, 0.3);
        }
    }
}

TEST_CASE("Arlequin2D_GlobalMultipliers","[Arlequin][2D]")
{
    // multipliers in the space of the global model, L2 coupling, coincident and nested meshes (the
    // gluing zone is made of global elements). With non-matching meshes the global elements cut by
    // the boundaries of the gluing zone degrade the rates (multipliers of small support), and the
    // H1 coupling with a multiplier space coarser than the local one leaves the fine modes of u_1
    // near the gluing boundary (alpha_1 -> 0) without control: not checked. For the same reason
    // quadratic triangles lose the optimal rates with nested meshes (quadrilaterals keep them)
    for (int order : {1, 2, 3}){
        for (bool nested : {false, true}){
            for (const Coupling &cp : {kL2, kL2GLS, kL2Grad}){
                Case c{2, false, order, true, true, cp};
                c.multiplier = ArlequinMultiplierSpace::kGlobal;
                c.nested = nested;
                CheckRates(c, 3, 0.3);
            }
        }
    }
    Case c{2, true, 1, true, true, kL2};
    c.multiplier = ArlequinMultiplierSpace::kGlobal;
    c.nested = true;
    CheckRates(c, 3, 0.3);
}
