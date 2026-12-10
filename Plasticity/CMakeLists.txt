
file(GLOB plasticity 
    PlasticityModel.h 
    PlasticityModel.cpp 
    MohrCoulomb.h 
    MohrCoulomb.cpp
    VonMises.h
    VonMises.cpp
    Tresca.h
    Tresca.cpp
    TrescaPerfectPlastic.h
    TrescaPerfecPlastic.cpp
    PlasticStep.h
    PlasticStep.cpp
    DruckerPrager.h
    DruckerPrager.cpp
    DruckerPrager2.h
    DruckerPrager2.cpp
)

set(PLASTICITY ${plasticity} PARENT_SCOPE)


