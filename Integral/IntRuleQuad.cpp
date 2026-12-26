#include <iostream> 
#include "IntRule1d.h"
#include "IntRuleQuad.h"

IntRuleQuad::IntRuleQuad(){
}

IntRuleQuad::IntRuleQuad(int order) {
    SetOrder(order);
}

void IntRuleQuad::SetOrder(int order) {
    fOrder = order;

#ifdef DEBUG_BUILD
    if (order < 0 || order > MaxOrder()) {
        PanicButton();
    }
#endif

    // Tensor product of 1D Gauss-Legendre rules. n points integrate exactly polynomials of
    // degree 2n-1 in each direction, so n = order/2 + 1 points are enough for degree `order`.
    const int n = order/2 + 1;
    VecDouble co(n), w(n);
    IntRule1d::gauleg(-1., 1., co, w);

    fPoints.resize(n*n,2);
    fWeights.resize(n*n);
    for (int i = 0; i < n; i++){
        for (int j = 0; j < n; j++){
            fPoints(i*n+j,0) = co[i];
            fPoints(i*n+j,1) = co[j];
            fWeights[i*n+j]  = w[i]*w[j];
        }
    }
}

void IntRuleQuad::gaulegQuad(const REAL x1, const REAL x2, VecDouble &co, VecDouble &w) {
    IntRule1d x;
    IntRule1d y;
    
    int n = w.size();   

    VecDouble cox(n);
    VecDouble coy(n);
    VecDouble wx(n);
    VecDouble wy(n);


    x.gauleg(x1, x2, cox, wx);
    y.gauleg(x1, x2, coy, wy);
    
    co.resize(2*n*n);
    w.resize(n * n);

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            co[j + i * n] = cox[j];
            co[j + i * n + n * n] = coy[i];
            w[n * i + j] = wx[i] * wy[j];
        }
    }
}
