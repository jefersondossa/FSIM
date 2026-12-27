#ifndef VTUGENERATOR_H
#define VTUGENERATOR_H

#include<fstream>
#include<iostream>
#include<string>
#include "Element.h"
#include "GraphMesh.h"

namespace VTUGenerator{
    /// Element-wise field written to the .vtu file. data holds either one value per printed
    /// cell (in the order of the cells) or one value per element of the computational mesh
    /// (indexed like CompMesh::ElementVec()).
    struct CustomCellField {
        std::string name;
        std::vector<double> data;
    };

    /// @brief Prints results in a .vtu file, readable in ParaView
    /// @param cmesh Computational mesh
    /// @param filename name of the output file
    /// @param scalnames scalar variables to be printed
    /// @param vecnames vector variables to be printed
    /// @param step (optional) step, for incremental and transient analyses 
    void PrintResults(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields = {}, int step = 0);
    void PrintResultsIsoparametric(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields = {}, int step = 0);
    void PrintResultsHierarquic(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields = {}, int step = 0);
    void PrintResultsGraph(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, int step = 0);

};

#endif