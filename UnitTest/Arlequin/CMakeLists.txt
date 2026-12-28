# Arlequin method with two overlapping meshes (Poisson problem): optimal convergence rates for
# elements of any order, isoparametric and hierarchical, coincident and non-matching meshes, and
# the L2, H1 and stabilized couplings (meshes generated in the code, no gmsh)
#   testArlequin1D: lines
#   testArlequin2D: quadrilaterals and triangles
#   testArlequin3D: hexahedra and tetrahedra
#   testArlequinElasticity: weak forms of the Elasticity module (linear, mixed, positional, transient)
foreach(test testArlequin1D testArlequin2D testArlequin3D testArlequinElasticity)
  add_unit_test(${test} ${test}.cpp)
endforeach()
