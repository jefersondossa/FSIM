enable_testing()

add_library(test_library STATIC test_main.cpp)
# set_property(TARGET test_library)
add_subdirectory(Poisson)
add_subdirectory(Elasticity)
add_subdirectory(Stokes)
add_subdirectory(Arlequin)

target_link_libraries(test_library PUBLIC fsarl_library Catch2::Catch2 Eigen3::Eigen)

add_unit_test(TestShapeFunction TestShapeFunction.cpp)
add_unit_test(TestGeom TestGeom.cpp)
add_unit_test(TestTensor TestTensor.cpp)
# add_unit_test(TestPoisson testPoisson.cpp)
