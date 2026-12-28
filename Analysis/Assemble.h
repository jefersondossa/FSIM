#ifndef ASSEMBLE_H
#define ASSEMBLE_H

#include "Analysis.h"
#include "LinearAnalysis.h"

namespace Assemble{
    void Monomodel(Analysis *fAnalysis, int mesh = 0, int startDOF = 0);
    void MonomodelMatrix(Analysis *fAnalysis, int mesh = 0, int startDOF = 0);
    void MonomodelVector(Analysis *fAnalysis, int mesh = 0, int startDOF = 0);
    void Arlequin(Analysis *fAnalysis);
    void ArlequinMatrix(Analysis *fAnalysis);
    void ArlequinVector(Analysis *fAnalysis);
    /// Coupling (Lagrange multiplier) terms of the Arlequin model (see Arlequin::AssembleCoupling);
    /// the starting equations of the meshes are those of the analysis (startDOF is not used)
    void Coupling(Analysis *fAnalysis, int startDOF = 0);
    void CouplingMatrix(Analysis *fAnalysis, int startDOF = 0);
    void CouplingVector(Analysis *fAnalysis, int startDOF = 0);
};




#endif