#include "ArlequinTestTools.h"

// Arlequin method in 3D (see ArlequinTestTools.h), light version: simple cases only (the
// intersections of non-matching tetrahedra and the elements of order 2 make the 3D cases expensive;
// the formulation is checked in detail by testArlequin1D and testArlequin2D). Two refinement levels,
// so the tolerance of the rates is larger than in 2D. Results of the finest mesh of each case in
// results_testArlequin3D/.

using namespace ArlequinTest;

namespace {
const Coupling kL2{false};
const Coupling kL2GLS{false, ArlequinStabilization::kGLS, ArlequinResidual::kLocal};
}

TEST_CASE("Arlequin3D_Hexahedra","[Arlequin][3D]")
{
    // linear hexahedra: coincident and non-matching meshes, L2 coupling with and without GLS
    for (bool matching : {true, false}){
        for (const Coupling &cp : {kL2, kL2GLS}) CheckRates(Case{3, false, 1, true, matching, cp}, 2, 0.5);
    }
    // quadratic hexahedra, coincident meshes
    CheckRates(Case{3, false, 2, true, true, kL2}, 2, 0.5);
}

TEST_CASE("Arlequin3D_Tetrahedra","[Arlequin][3D]")
{
    // linear tetrahedra, coincident meshes
    CheckRates(Case{3, true, 1, true, true, kL2}, 2, 0.5);
}

TEST_CASE("Arlequin3D_GlobalMultipliers","[Arlequin][3D]")
{
    // multipliers in the space of the global model, linear hexahedra, nested meshes
    Case c{3, false, 1, true, true, kL2};
    c.multiplier = ArlequinMultiplierSpace::kGlobal;
    c.nested = true;
    CheckRates(c, 2, 0.5);
}
