#include "ArlequinMultiplier.h"
#include <algorithm>
#include <iostream>
#include "IntPointData.h"

ArlequinMultiplier::ArlequinMultiplier(int matid, int dim, int nstate) : WeakForm(matid, nstate){
    fDimension = dim;
    fType = WeakFormType::kArlequinMultiplier;
}

int ArlequinMultiplier::VariableIndex(const std::string &name) const{
    if (name == "Multiplier")           return 1;
    if (name == "MultiplierDerivative") return 2;
    if (name == "ExactMultiplier")      return 3;
    if (name == "MultiplierError")      return 4;
    std::cout << "ArlequinMultiplier: post process variable " << name << " not implemented\n";
    PanicButton();
    return -1;
}

int ArlequinMultiplier::NSolutionVariables(int var) const{
    switch (var){
        case 1: return fNState == 1 ? 1 : std::max(3, fNState);   // vectors: 3 components (.vtu)
        case 2: return 3;
        case 3:
        case 4: return 1;
        default:
            PanicButton();
            return -1;
    }
}

void ArlequinMultiplier::Solution(IntPointData &data, int var, VecDouble &Sol){
    Sol.setZero();
    switch (var){
        case 1:
            for (int k = 0; k < fNState; k++) Sol[k] = data.fSol[k];
            return;
        case 2: {
            // derivatives along the local axes of the element (for a line, along its unit tangent)
            const int eldim = data.fAxes0.cols();
            for (int d = 0; d < eldim && d < 3; d++) Sol[d] = data.fDSolDx(0,d);
            return;
        }
        case 3:
            if (fExact) Sol[0] = fExact(data.fX);
            return;
        case 4:
            if (fExact) Sol[0] = data.fSol[0] - fExact(data.fX);
            return;
        default:
            PanicButton();
    }
}
