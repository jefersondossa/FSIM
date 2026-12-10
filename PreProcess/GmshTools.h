#ifndef GMSHTOOLS_H
#define GMSHTOOLS_H

#include "GeoMesh.h"
#include <map>
#include <string>
    
class GeoMesh;
class Element;

#define GMSH_SHIFT 1

namespace GmshTools{

    /// @brief Renumbers the mesh nodes using METIS to reduce global stiffness bandwidth
    /// @param cmesh Computational mesh
    void RenumberConnectivity(GeoMesh * cmesh);

    void BuildNeighbourInformation(GeoMesh * cmesh);

    /** @brief Reads geometric mesh file from GMsh (.msh)
     * @param gmesh [output] Reference to a geometric mesh to be filled with elements from msh file
     * @param file_name Relative path to the .msh file you want to read
    */
    void Read(GeoMesh& gmesh, const std::string& file_name);
    
    /** @brief Reads geometric mesh file from GMsh (.msh version 3)
     * @param gmesh [output] Reference to a geometric mesh to be filled with elements from msh file
     * @param file_name Relative path to the .msh file you want to read
    */
    void Read3(GeoMesh &gmesh, const std::string &file_name);

    /** @brief Reads geometric mesh file from GMsh (.msh version 4.1)
     * @param gmesh [output] Reference to a geometric mesh to be filled with elements from msh file
     * @param file_name Relative path to the .msh file you want to read
    */
    void Read4(GeoMesh &gmesh, const std::string &file_name);

    /** @brief Generates a mesh by calling the gmsh executable on a .geo file.
     *
     * Runs: gmsh <geoFile> -<dimension> -order <order> -format msh41
     *            [-setnumber <name> <value> ...] -o <mshFile>
     * The gmsh output is written to <mshFile>.log.
     * Parameters given in "parameters" override the values of variables declared
     * in the .geo file with DefineConstant[...] (e.g. the number of elements).
     * The executable is taken from the argument, or from the environment variable
     * GMSH_EXECUTABLE when the argument is empty, or "gmsh" (from the PATH).
     *
     * @param geoFile    path to the .geo file
     * @param mshFile    path of the .msh file to be written (version 4.1)
     * @param dimension  mesh dimension (1, 2 or 3)
     * @param order      geometric order of the elements (1: linear, 2: quadratic, ...)
     * @param parameters values passed to gmsh with -setnumber
     * @param gmshExecutable gmsh executable (optional)
     * @return true if gmsh finished successfully and the .msh file exists
    */
    bool GenerateMesh(const std::string &geoFile, const std::string &mshFile,
                      int dimension, int order,
                      const std::map<std::string, double> &parameters = {},
                      const std::string &gmshExecutable = "");

};


#endif