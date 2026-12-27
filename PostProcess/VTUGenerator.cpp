#include "VTUGenerator.h"

namespace {
/// Writes a custom cell field, one value per cell of the graph mesh. The field may hold one
/// value per printed cell (in the order of the cells) or one value per element of the
/// computational mesh (indexed like cmesh->ElementVec()).
void WriteCustomCellField(std::fstream &output_v, const VTUGenerator::CustomCellField &field,
                          CompMesh *cmesh, GraphMesh *graphmesh){
    const int ncells = graphmesh->NElements();
    const bool perCell = field.data.size() == (size_t) ncells;
    const bool perElement = field.data.size() == (size_t) cmesh->NElements();
    if (!perCell && !perElement){
        std::cout << "VTUGenerator: custom field " << field.name << " has " << field.data.size()
                  << " values, but there are " << ncells << " cells and " << cmesh->NElements()
                  << " mesh elements\n";
        PanicButton();
    }
    output_v <<"      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
             << "Name=\""<< field.name <<"\" format=\"ascii\">" << std::endl;
    for (int i = 0; i < ncells; i++){
        output_v << field.data[perCell ? i : graphmesh->GraphElementToMeshElement(i)] << std::endl;
    }
    output_v << "      </DataArray> " << std::endl;
}
}


void VTUGenerator::PrintResultsGraph(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, int step){

    auto graphmesh = cmesh->GetGraphMesh();

    //    std::cout << "Printing Velocity Results" << std::endl;
    std::string s = filename + std::to_string(step) + ".vtu";
    
    std::fstream output_v(s.c_str(), std::ios_base::out);

    output_v << "<?xml version=\"1.0\"?>" << std::endl
             << "<VTKFile type=\"UnstructuredGrid\">" << std::endl
             << "  <UnstructuredGrid>" << std::endl
             << "  <Piece NumberOfPoints=\"" << graphmesh->NNodes()
             << "\"  NumberOfCells=\"" << graphmesh->NElements()
             << "\">" << std::endl;

    //WRITE NODAL COORDINATES
    output_v << "    <Points>" << std::endl
             << "      <DataArray type=\"Float64\" "
             << "NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;

    for (int i=0; i<graphmesh->NNodes(); i++){
        auto x = graphmesh->Node(i);
        output_v << x[0] << " " << x[1] << " " << x[2] << std::endl;        
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Points>" << std::endl;
    
    //WRITE ELEMENT CONNECTIVITY
    output_v << "    <Cells>" << std::endl
             << "      <DataArray type=\"Int32\" "
             << "Name=\"connectivity\" format=\"ascii\">" << std::endl;
    
    for (int i=0; i<graphmesh->NElements(); i++){
        auto connec=graphmesh->Connect(i);
        for (int k = 0; k < connec.size(); k++)
        {
            output_v << connec[k] << " ";
        }
        output_v << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE OFFSETS IN DATA ARRAY
    output_v << "      <DataArray type=\"Int32\""
             << " Name=\"offsets\" format=\"ascii\">" << std::endl;
    
    int aux = 0;
    for (int i=0; i<graphmesh->NElements(); i++){
        aux += graphmesh->Connect(i).size();
        output_v << aux << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE ELEMENT TYPES
    output_v << "      <DataArray type=\"UInt8\" Name=\"types\" "
             << "format=\"ascii\">" << std::endl;

    for (int i=0; i<graphmesh->NElements(); i++){
        output_v << graphmesh->ElType(i) << std::endl;
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Cells>" << std::endl;

    //WRITE NODAL RESULTS
    output_v << "    <PointData>" << std::endl;

    //Scalar values
    std::map<int,std::vector<VecDouble>> scalSol;
    std::map<int,std::vector<VecDouble>> vectSol;
    // std::vector<std::vector<VecDouble,scalnames.size()>,graphmesh->NNodes()> scalSol;
    // Graph cells skip the lower dimensional (boundary) elements, so cell iel is the mesh
    // element GraphElementToMeshElement(iel), not ElementVec()[iel]
    for (int iel = 0; iel < graphmesh->NElements(); iel++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(iel)];
        auto graphconnect = graphmesh->Connect(iel);
        if (compel->Dimension() != cmesh->Dimension()) continue;

        // every node of the cell (not only the corners) needs a value
        for (int inode = 0; inode < compel->Reference()->NGeometricNodes(); inode++){
            auto xparametric = compel->Reference()->NodeCoord(inode);
            compel->IntegrationData().fAdimCoord = xparametric;
            if (!compel->IntegrationData().fNeedsSol || !compel->IntegrationData().fNeedsDSol){
                compel->IntegrationData().fNeedsSol = true;
                compel->IntegrationData().fNeedsDSol = true;
                compel->IntegrationData().fSol.resize(compel->GetWeakForm()->NState());
                compel->IntegrationData().fDSolDx.resize(compel->GetWeakForm()->NState(),compel->Dimension());
            }
            compel->Reference()->ComputeJacobian(compel->IntegrationData());
            compel->ComputeSpatialDerivatives();
            compel->interpolateSolution();
            compel->interpolateSolDerivatives();
            
            for (int iscal = 0; iscal < scalnames.size(); iscal++){
                int varindex = compel->GetWeakForm()->VariableIndex(scalnames[iscal]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                scalSol[graphconnect[inode]].push_back(Sol);
            }
            for (int ivect = 0; ivect < vecnames.size(); ivect++){
                int varindex = compel->GetWeakForm()->VariableIndex(vecnames[ivect]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                vectSol[graphconnect[inode]].push_back(Sol);
            }
        }
    }
    
    for (int iscal = 0; iscal < scalnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
            << "Name=\"" << scalnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            // if (scalSol[i].size()==0){
                // output_v <<std::scientific<< "0" << std::endl;
            // }else{
                output_v <<std::scientific<< scalSol[i][iscal][0] << std::endl;
            // }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    for (int iscal = 0; iscal < vecnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"3\" "
            << "Name=\"" << vecnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            // if (vectSol[i].size()==0){
                // output_v <<std::scientific<< "0,0,0" << std::endl;
            // }else{
                output_v<<std::scientific << vectSol[i][iscal][0] << " " << vectSol[i][iscal][1] << " " << vectSol[i][iscal][2] << std::endl;    
            // }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    




    output_v << "    </PointData>" << std::endl; 

    //WRITE ELEMENT RESULTS
    output_v << "    <CellData>" << std::endl;
    
    //Some element wise result
    output_v <<"      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
                << "Name=\"Material\" format=\"ascii\">" << std::endl;
    for (int i=0; i<graphmesh->NElements(); i++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)];
        int matid = compel->GetWeakForm()->Id();
        output_v << matid << std::endl;
    };
    output_v << "      </DataArray> " << std::endl;
    
    output_v << "    </CellData>" << std::endl; 

    //FINALIZE OUTPUT FILE
    output_v << "  </Piece>" << std::endl;
    output_v << "  </UnstructuredGrid>" << std::endl
             << "</VTKFile>" << std::endl;

}

void VTUGenerator::PrintResults(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields, int step){

    if (cmesh->GetApproxType() == ApproxType::EIsoparametric){
        PrintResultsIsoparametric(cmesh,filename,scalnames,vecnames,custom_cel_fields,step);
    }else if (cmesh->GetApproxType() == ApproxType::EHierarquic){
        PrintResultsHierarquic(cmesh,filename,scalnames,vecnames,custom_cel_fields,step);
    }else{
        std::cout << "VTUGenerator::PrintResults - Unknown approximation type." << std::endl;
        PanicButton();
    }

}


void VTUGenerator::PrintResultsIsoparametric(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields, int step){

    //    std::cout << "Printing Velocity Results" << std::endl;
    std::string s = filename + std::to_string(step) + ".vtu";
    
    std::fstream output_v(s.c_str(), std::ios_base::out);

    //Skip enchiched elements.
    std::set<int> elsToPrint;
    for (int iel = 0; iel < cmesh->NElements(); iel++){
        auto compel = cmesh->ElementVec()[iel];
        if (!compel) continue;
        if (compel->Dimension() != cmesh->Dimension()) continue;
        WeakForm* weak = compel->GetWeakForm();
        if (weak == nullptr || 
            weak->Type() == WeakFormType::kMixedGlobalLocalEnrichment || 
            weak->Type() == WeakFormType::kGlobalLocalEnrichment ||
            weak->Type() == WeakFormType::kInterpolatedBC ||
            weak->Type() == WeakFormType::kL2Projection
        ) continue;

        elsToPrint.insert(compel->Index());
    }

    auto graphmesh = cmesh->GetGraphMesh(elsToPrint);


    output_v << "<?xml version=\"1.0\"?>" << std::endl
             << "<VTKFile type=\"UnstructuredGrid\">" << std::endl
             << "  <UnstructuredGrid>" << std::endl
             << "  <Piece NumberOfPoints=\"" << graphmesh->NNodes()
             << "\"  NumberOfCells=\"" << graphmesh->NElements()
             << "\">" << std::endl;

    //WRITE NODAL COORDINATES
    output_v << "    <Points>" << std::endl
             << "      <DataArray type=\"Float64\" "
             << "NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;

    for (int inode=0; inode<graphmesh->NNodes(); inode++){
        auto x = graphmesh->Node(inode);
        for(std::size_t i = 0; i < 3; i++) {
            output_v << x[i] << " ";    
        }
        output_v << std::endl;
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Points>" << std::endl;
    
    //WRITE ELEMENT CONNECTIVITY
    output_v << "    <Cells>" << std::endl
             << "      <DataArray type=\"Int32\" "
             << "Name=\"connectivity\" format=\"ascii\">" << std::endl;
    
    for (int i=0; i<graphmesh->NElements(); i++){
        auto graphconnect = graphmesh->Connect(i);
        for (int k = 0; k < graphconnect.size(); k++)
        {
            output_v << graphconnect[k] << " ";
        }
        output_v << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE OFFSETS IN DATA ARRAY
    output_v << "      <DataArray type=\"Int32\""
             << " Name=\"offsets\" format=\"ascii\">" << std::endl;
    
    int aux = 0;
    for (int i=0; i<graphmesh->NElements(); i++){
        aux += cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)]->Reference()->NGeometricNodes();
        output_v << aux << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE ELEMENT TYPES
    output_v << "      <DataArray type=\"UInt8\" Name=\"types\" "
             << "format=\"ascii\">" << std::endl;

    for (int i=0; i<graphmesh->NElements(); i++){
        output_v << cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)]->Reference()->PrintType() << std::endl;
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Cells>" << std::endl;

    //WRITE NODAL RESULTS
    output_v << "    <PointData>" << std::endl;

    //Scalar values
    std::map<int,std::vector<VecDouble>> scalSol;
    std::map<int,std::vector<VecDouble>> vectSol;
    // std::vector<std::vector<VecDouble,scalnames.size()>,graphmesh->NNodes()> scalSol;
    for (int i=0; i<graphmesh->NElements(); i++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)];
        auto graphconnect = graphmesh->Connect(i);
        if (compel->Dimension() != cmesh->Dimension()) continue;

        for (int inode = 0; inode < compel->Reference()->NGeometricNodes(); inode++){
            auto xparametric = compel->Reference()->NodeCoord(inode);
            compel->IntegrationData().fAdimCoord = xparametric;
            if (!compel->IntegrationData().fNeedsSol || !compel->IntegrationData().fNeedsDSol){
                compel->IntegrationData().fNeedsSol = true;
                compel->IntegrationData().fNeedsDSol = true;
                compel->IntegrationData().fSol.resize(compel->GetWeakForm()->NState());
                compel->IntegrationData().fDSolDx.resize(compel->GetWeakForm()->NState(),cmesh->Dimension());
            }
            compel->Reference()->ComputeJacobian(compel->IntegrationData());
            compel->ComputeSpatialDerivatives();
            compel->interpolateSolution();
            compel->interpolateSolDerivatives();
            if (compel->IntegrationData().fNeedsTimeDerivatives){
                compel->interpolateSolDTimeDerivatives();
            }
            
            for (int iscal = 0; iscal < scalnames.size(); iscal++){
                if (!compel->GetWeakForm()) continue;
                int varindex = compel->GetWeakForm()->VariableIndex(scalnames[iscal]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                if (scalSol[graphconnect[inode]].size()==0){
                    scalSol[graphconnect[inode]].resize(scalnames.size());
                }
                scalSol[graphconnect[inode]][iscal]=Sol;
            }
            for (int ivect = 0; ivect < vecnames.size(); ivect++){
                if (!compel->GetWeakForm()) continue;
                int varindex = compel->GetWeakForm()->VariableIndex(vecnames[ivect]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                if (vectSol[graphconnect[inode]].size()==0){
                    vectSol[graphconnect[inode]].resize(vecnames.size());
                }
                vectSol[graphconnect[inode]][ivect]=Sol;
            }
        }
    }
    // for (int iel = 0; iel < cmesh->NElements(); iel++){
    //     auto compel = cmesh->ElementVec()[iel];
    //     if (compel->Dimension() == cmesh->Dimension()) continue;
    //     auto graphconnect = cmesh->ElementVec()[iel]->getConnectivity();
    //     for (int i = 0; i < graphconnect.size(); i++){
    //         auto meshnode = graphconnect[i];//graphmesh->GraphNodeToMeshNode(graphconnect[i]);
    //         auto graphnode = graphmesh->MeshNodeToGraphNode(meshnode);
    //         scalSol[graphconnect[i]] = scalSol[graphnode];
    //         vectSol[graphconnect[i]] = vectSol[graphnode];
    //     }
    // }
    
    for (int iscal = 0; iscal < scalnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
            << "Name=\"" << scalnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            if (scalSol[i].size()==0){
                output_v <<std::scientific<< "0" << std::endl;
            }else{
                output_v <<std::scientific<< scalSol[i][iscal][0] << std::endl;
            }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    for (int iscal = 0; iscal < vecnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"3\" "
            << "Name=\"" << vecnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            if (vectSol[i].size()==0){
                output_v <<std::scientific<< "0 0 0" << std::endl;
            }else{
                    output_v<<std::scientific << vectSol[i][iscal][0] << " " << vectSol[i][iscal][1] << " " << vectSol[i][iscal][2] << std::endl;    
            }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    




    output_v << "    </PointData>" << std::endl; 

    //WRITE ELEMENT RESULTS
    output_v << "    <CellData>" << std::endl;
    
    //Some element wise result
    output_v <<"      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
                << "Name=\"Material\" format=\"ascii\">" << std::endl;
    for (int i=0; i<graphmesh->NElements(); i++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)];
        int matid;
        if (compel->GetWeakForm() == nullptr){
            matid = -1;
        }else{
            matid = compel->GetWeakForm()->Id();
        }
        output_v << matid << std::endl;
    };
    output_v << "      </DataArray> " << std::endl;

    for(const auto& custom_cell_field : custom_cel_fields) {
        WriteCustomCellField(output_v, custom_cell_field, cmesh, graphmesh);
    }
    
    output_v << "    </CellData>" << std::endl; 

    //FINALIZE OUTPUT FILE
    output_v << "  </Piece>" << std::endl;
    output_v << "  </UnstructuredGrid>" << std::endl
             << "</VTKFile>" << std::endl;

}




void VTUGenerator::PrintResultsHierarquic(CompMesh *cmesh, std::string filename, std::vector<std::string> &scalnames, std::vector<std::string> &vecnames, const std::vector<CustomCellField>& custom_cel_fields, int step){

    auto graphmesh = cmesh->GetGraphMesh();

    //    std::cout << "Printing Velocity Results" << std::endl;
    std::string s = filename + std::to_string(step) + ".vtu";
    
    std::fstream output_v(s.c_str(), std::ios_base::out);

    output_v << "<?xml version=\"1.0\"?>" << std::endl
             << "<VTKFile type=\"UnstructuredGrid\">" << std::endl
             << "  <UnstructuredGrid>" << std::endl
             << "  <Piece NumberOfPoints=\"" << graphmesh->NNodes()
             << "\"  NumberOfCells=\"" << graphmesh->NElements()
             << "\">" << std::endl;

    //WRITE NODAL COORDINATES
    output_v << "    <Points>" << std::endl
             << "      <DataArray type=\"Float64\" "
             << "NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;

    for (int inode=0; inode<graphmesh->NNodes(); inode++){
        auto x = graphmesh->Node(inode);
        for(std::size_t i = 0; i < 3; i++) {
            output_v << x[i] << " ";    
        }
        output_v << std::endl;
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Points>" << std::endl;
    
    //WRITE ELEMENT CONNECTIVITY
    output_v << "    <Cells>" << std::endl
             << "      <DataArray type=\"Int32\" "
             << "Name=\"connectivity\" format=\"ascii\">" << std::endl;
    
    for (int i=0; i<graphmesh->NElements(); i++){
        auto connec=graphmesh->Connect(i);
        for (int k = 0; k < connec.size(); k++)
        {
            output_v << connec[k] << " ";
        }
        output_v << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE OFFSETS IN DATA ARRAY
    output_v << "      <DataArray type=\"Int32\""
             << " Name=\"offsets\" format=\"ascii\">" << std::endl;
    
    int aux = 0;
    for (int i=0; i<graphmesh->NElements(); i++){
        aux += graphmesh->Connect(i).size();
        output_v << aux << std::endl;
    };
    output_v << "      </DataArray>" << std::endl;
  
    //WRITE ELEMENT TYPES
    output_v << "      <DataArray type=\"UInt8\" Name=\"types\" "
             << "format=\"ascii\">" << std::endl;

    for (int i=0; i<graphmesh->NElements(); i++){
        output_v << graphmesh->ElType(i) << std::endl;
    };

    output_v << "      </DataArray>" << std::endl
             << "    </Cells>" << std::endl;

    //WRITE NODAL RESULTS
    output_v << "    <PointData>" << std::endl;

    //Scalar values
    std::map<int,std::vector<VecDouble>> scalSol;
    std::map<int,std::vector<VecDouble>> vectSol;
    // std::vector<std::vector<VecDouble,scalnames.size()>,graphmesh->NNodes()> scalSol;
    for (int iel = 0; iel < graphmesh->NElements(); iel++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(iel)];
        auto graphconnect = graphmesh->Connect(iel);
        if (compel->Dimension() != cmesh->Dimension()) continue;
        int nelnodes = compel->Reference()->NGeometricNodes();
        for (int inode = 0; inode < nelnodes; inode++){
            auto xparametric = compel->Reference()->NodeCoord(inode);
            compel->IntegrationData().fAdimCoord = xparametric;
            if (!compel->IntegrationData().fNeedsSol || !compel->IntegrationData().fNeedsDSol){
                compel->IntegrationData().fNeedsSol = true;
                compel->IntegrationData().fNeedsDSol = true;
                compel->IntegrationData().fSol.resize(compel->GetWeakForm()->NState());
                compel->IntegrationData().fDSolDx.resize(compel->GetWeakForm()->NState(),compel->Dimension());
            }
            compel->Reference()->ComputeJacobian(compel->IntegrationData());
            compel->ComputeSpatialDerivatives();
            compel->interpolateSolution();
            compel->interpolateSolDerivatives();
            if (compel->IntegrationData().fNeedsTimeDerivatives){
                compel->interpolateSolDTimeDerivatives();
            }
            
            for (int iscal = 0; iscal < scalnames.size(); iscal++){
                int varindex = compel->GetWeakForm()->VariableIndex(scalnames[iscal]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                if (scalSol[graphconnect[inode]].size()==0){
                    scalSol[graphconnect[inode]].resize(scalnames.size());
                }
                scalSol[graphconnect[inode]][iscal]=Sol;
            }
            for (int ivect = 0; ivect < vecnames.size(); ivect++){
                if (!compel->GetWeakForm())continue;
                int varindex = compel->GetWeakForm()->VariableIndex(vecnames[ivect]);
                int nvar = compel->GetWeakForm()->NSolutionVariables(varindex);
                VecDouble Sol(nvar);
                compel->Solution(varindex,Sol);
                if (vectSol[graphconnect[inode]].size()==0){
                    vectSol[graphconnect[inode]].resize(vecnames.size());
                }
                vectSol[graphconnect[inode]][ivect]=Sol;
            }
        }
    }
    // for (int iel = 0; iel < cmesh->NElements(); iel++){
    //     auto compel = cmesh->ElementVec()[iel];
    //     if (compel->Dimension() == cmesh->Dimension()) continue;
    //     auto graphconnect = cmesh->ElementVec()[iel]->getConnectivity();
    //     for (int i = 0; i < graphconnect.size(); i++){
    //         auto meshnode = graphconnect[i];//graphmesh->GraphNodeToMeshNode(graphconnect[i]);
    //         auto graphnode = graphmesh->MeshNodeToGraphNode(meshnode);
    //         scalSol[graphconnect[i]] = scalSol[graphnode];
    //         vectSol[graphconnect[i]] = vectSol[graphnode];
    //     }
    // }
    
    for (int iscal = 0; iscal < scalnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
            << "Name=\"" << scalnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            // if (scalSol[i].size()==0){
                // output_v <<std::scientific<< "0" << std::endl;
            // }else{
                output_v <<std::scientific<< scalSol[i][iscal][0] << std::endl;
            // }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    for (int iscal = 0; iscal < vecnames.size(); iscal++){
        output_v<< "      <DataArray type=\"Float64\" NumberOfComponents=\"3\" "
            << "Name=\"" << vecnames[iscal] << "\" format=\"ascii\">" << std::endl;
        for (int i=0; i<graphmesh->NNodes(); i++){
            if (vectSol[i].size()==0){
               output_v <<std::scientific<< "0 0 0" << std::endl;
            }else{
                output_v<<std::scientific << vectSol[i][iscal][0] << " " << vectSol[i][iscal][1] << " " << vectSol[i][iscal][2] << std::endl;    
            }
        }
        output_v << "      </DataArray> " << std::endl;
    }
    
    




    output_v << "    </PointData>" << std::endl; 

    //WRITE ELEMENT RESULTS
    output_v << "    <CellData>" << std::endl;
    
    //Some element wise result
    output_v <<"      <DataArray type=\"Float64\" NumberOfComponents=\"1\" "
                << "Name=\"Material\" format=\"ascii\">" << std::endl;
    // Graph cells skip the lower dimensional (boundary) elements, so cell i is the mesh
    // element GraphElementToMeshElement(i), not ElementVec()[i]
    for (int i=0; i<graphmesh->NElements(); i++){
        auto compel = cmesh->ElementVec()[graphmesh->GraphElementToMeshElement(i)];
        int matid;
        if (compel->GetWeakForm() == nullptr){
            matid = -1;
        }else{
            matid = compel->GetWeakForm()->Id();
        }
        output_v << matid << std::endl;
    };
    output_v << "      </DataArray> " << std::endl;

    for(const auto& custom_cell_field : custom_cel_fields) {
        WriteCustomCellField(output_v, custom_cell_field, cmesh, graphmesh);
    }
    
    output_v << "    </CellData>" << std::endl; 

    //FINALIZE OUTPUT FILE
    output_v << "  </Piece>" << std::endl;
    output_v << "  </UnstructuredGrid>" << std::endl
             << "</VTKFile>" << std::endl;

}

