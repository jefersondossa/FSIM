#include "NavierStokes.h"
#include <cstring>

NavierStokes::NavierStokes(int matid, int dim, REAL density, REAL viscosity) : Stokes(matid,dim,density,viscosity) {
    this->fType = WeakFormType::kNavierStokes;
};

void NavierStokes::ComputePointState(IntPointData &data, PointState &state) const {
    Stokes::ComputePointState(data, state);
    state.adv = data.fSol.head(fDimension);
    state.convection = true;
}

int NavierStokes::VariableIndex(const std::string &name) const{
    if(!strcmp("Velocity",name.c_str()))           return 1;
    if(!strcmp("Pressure",name.c_str()))           return 2;
    if(!strcmp("ExactVelocity",name.c_str()))      return 3;
    if(!strcmp("ExactPressure",name.c_str()))      return 4;
    return -1;
};

int NavierStokes::NSolutionVariables(int var) const{
    switch (var)
    {
    case 1:
    case 3:
        return 3;
    case 2:
    case 4:
        return 1;
    default:
        return -1;
    }
};
