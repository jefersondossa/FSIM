#ifndef POISSON_CONVERGENCE_TOOLS_H
#define POISSON_CONVERGENCE_TOOLS_H

// Helpers shared by the 2D and 3D Poisson convergence tests.
// GMSH_EXECUTABLE, POISSON_DATA_DIR (where the .geo files are) and
// POISSON_MESH_DIR (where the generated meshes are written) are defined by CMake.

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch.hpp>

namespace PoissonConvergence {

/// Generates a mesh with gmsh from a .geo file of POISSON_DATA_DIR and returns the .msh path.
/// @param geo      .geo file name (e.g. "placa.geo")
/// @param dim      mesh dimension passed to gmsh (-2 or -3)
/// @param order    geometric order of the elements (-order)
/// @param ndiv     number of divisions per side (sets the geo constant N)
/// @param flagName name of the geo constant that selects the element type ("quad", "hexa")
/// @param flag     value of that constant
inline std::string GenerateMesh(const std::string &geo, int dim, int order, int ndiv,
                                const std::string &flagName, int flag){
    std::ostringstream mesh;
    mesh << POISSON_MESH_DIR << "/" << geo.substr(0, geo.find('.'))
         << "_" << flagName << flag << "_p" << order << "_N" << ndiv << ".msh";

    std::ostringstream cmd;
    cmd << "\"" << GMSH_EXECUTABLE << "\" \"" << POISSON_DATA_DIR << "/" << geo << "\""
        << " -" << dim << " -order " << order
        << " -setnumber N " << ndiv << " -setnumber " << flagName << " " << flag
        << " -format msh41 -v 1 -o \"" << mesh.str() << "\"";

    INFO("gmsh command: " << cmd.str());
    REQUIRE(std::system(cmd.str().c_str()) == 0);
    return mesh.str();
}

/// Rates between consecutive refinements: log(e_i/e_{i+1}) / log(h_i/h_{i+1})
inline std::vector<double> Rates(const std::vector<double> &h, const std::vector<double> &err){
    std::vector<double> rates;
    for (size_t i = 1; i < err.size(); i++){
        rates.push_back(std::log(err[i-1]/err[i]) / std::log(h[i-1]/h[i]));
    }
    return rates;
}

/// Prints the convergence table and checks the rate of the two finest meshes
/// against the theoretical rates: p+1 in the L2 norm and p in the H1 norm.
inline void CheckRates(const std::string &label, int order, const std::vector<double> &h,
                       const std::vector<double> &errL2, const std::vector<double> &errH1,
                       double margin = 0.25){
    std::vector<double> rL2 = Rates(h, errL2);
    std::vector<double> rH1 = Rates(h, errH1);

    std::cout << "\n" << label << "\n"
              << std::setw(12) << "h" << std::setw(16) << "L2 error" << std::setw(10) << "rate"
              << std::setw(16) << "H1 error" << std::setw(10) << "rate" << "\n";
    for (size_t i = 0; i < h.size(); i++){
        std::cout << std::scientific << std::setprecision(4)
                  << std::setw(12) << h[i] << std::setw(16) << errL2[i];
        if (i > 0) std::cout << std::fixed << std::setprecision(3) << std::setw(10) << rL2[i-1];
        else       std::cout << std::setw(10) << "-";
        std::cout << std::scientific << std::setprecision(4) << std::setw(16) << errH1[i];
        if (i > 0) std::cout << std::fixed << std::setprecision(3) << std::setw(10) << rH1[i-1];
        else       std::cout << std::setw(10) << "-";
        std::cout << "\n";
    }
    std::cout << std::defaultfloat;

    INFO(label);
    CHECK(rL2.back() == Approx(order + 1.).margin(margin));
    CHECK(rH1.back() == Approx(order).margin(margin));
}

} // namespace PoissonConvergence

#endif
