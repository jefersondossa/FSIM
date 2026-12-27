# Solid mechanics tests: elasticity (2D/3D), trusses, beams and frames.
# ELASTICITY_DATA_DIR points to this folder, where the meshes (.msh/.geo) are stored.

foreach(target testTruss testBeam testFrame testFrame2)
  add_executable(${target} ${target}.cpp)
  target_link_libraries(${target} PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})
  target_compile_definitions(${target} PRIVATE ELASTICITY_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
endforeach()

# 2D and 3D linear elasticity convergence tests (Elasticity2D and Elasticity3D weak forms),
# analogous to the Poisson ones. The meshes are generated with gmsh from placa.geo and cubo.geo
# (same files and physical tags as UnitTest/Poisson). The convergence helpers come from
# UnitTest/Poisson/PoissonConvergenceTools.h.
find_program(GMSH_EXECUTABLE gmsh)
if (GMSH_EXECUTABLE)
  add_unit_test(testElasticity2D testElasticity2D.cpp)
  add_unit_test(testElasticity3D testElasticity3D.cpp)
  # Mixed u-p formulation (MixedElasticity), lowest order Taylor-Hood elements, 2D and 3D
  add_unit_test(testMixedElasticity testMixedElasticity.cpp)
  foreach(target testElasticity2D testElasticity3D testMixedElasticity)
    target_include_directories(${target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../Poisson)
    target_compile_definitions(${target} PRIVATE
      GMSH_EXECUTABLE="${GMSH_EXECUTABLE}"
      POISSON_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
      POISSON_MESH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  endforeach()
else()
  message(WARNING "gmsh not found: testElasticity2D, testElasticity3D and testMixedElasticity will not be built")
endif()
