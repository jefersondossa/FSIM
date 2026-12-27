#ifndef ELASTICITY_EXACT_SOLUTION_H
#define ELASTICITY_EXACT_SOLUTION_H

// Manufactured solution shared by the 2D and 3D linear elasticity convergence tests.
//
// Each displacement component is a product of sines,
//     u_i(x) = A_i * prod_d sin(k_id * pi * x_d),
// which vanishes on the boundary of the unit square/cube (homogeneous Dirichlet conditions)
// and is not polynomial, so no finite element space reproduces it and the errors decay at
// the theoretical rates for every order.
//
// For an isotropic material the body force that balances it is (Navier equations)
//     f = -div(sigma) = -( mu * Laplacian(u) + (lambda + mu) * grad(div u) ),
// valid in 3D and in plane strain with the Lame constants, and in plane stress with
// lambda replaced by lambda* = E nu / (1 - nu^2).

#include "DataTypes.h"
#include <cmath>

namespace ElasticityConvergence {

template<int DIM>
struct SineSolution {
    /// Wave numbers k_id of component i in direction d
    int k[DIM][DIM];
    /// Amplitude of each component
    REAL amp[DIM];

    /// Value, gradient and Hessian of the component i at x
    void Eval(int i, const VecDouble &x, REAL &u, REAL grad[DIM], REAL hess[DIM][DIM]) const {
        REAL s[DIM], c[DIM], w[DIM];
        for (int d = 0; d < DIM; d++){
            w[d] = k[i][d]*M_PI;
            s[d] = std::sin(w[d]*x[d]);
            c[d] = std::cos(w[d]*x[d]);
        }
        // product of the sines, skipping the directions a and b (-1 skips none)
        auto prodS = [&](int a, int b){
            REAL p = amp[i];
            for (int d = 0; d < DIM; d++) if (d != a && d != b) p *= s[d];
            return p;
        };
        u = prodS(-1,-1);
        for (int a = 0; a < DIM; a++){
            grad[a] = w[a]*c[a]*prodS(a,-1);
            for (int b = 0; b < DIM; b++){
                hess[a][b] = (a == b) ? -w[a]*w[a]*u : w[a]*c[a]*w[b]*c[b]*prodS(a,b);
            }
        }
    }

    /// Exact displacement u[i] and gradient gradU(i,j) = du_i/dx_j (convention of the weak forms)
    void Exact(const VecDouble &x, VecDouble &u, MatrixDouble &gradU) const {
        for (int i = 0; i < DIM; i++){
            REAL g[DIM], h[DIM][DIM];
            Eval(i, x, u[i], g, h);
            for (int j = 0; j < DIM; j++) gradU(i,j) = g[j];
        }
    }

    /// Body force f = -( mu Laplacian(u) + (lambda + mu) grad(div u) )
    void Force(const VecDouble &x, REAL lambda, REAL mu, VecDouble &f) const {
        REAL u[DIM], g[DIM][DIM], h[DIM][DIM][DIM];
        for (int i = 0; i < DIM; i++) Eval(i, x, u[i], g[i], h[i]);
        for (int i = 0; i < DIM; i++){
            REAL laplacian = 0., gradDiv = 0.;
            for (int d = 0; d < DIM; d++){
                laplacian += h[i][d][d];
                gradDiv   += h[d][d][i];   // d/dx_i (du_d/dx_d)
            }
            f[i] = -(mu*laplacian + (lambda + mu)*gradDiv);
        }
    }
};

} // namespace ElasticityConvergence

#endif
