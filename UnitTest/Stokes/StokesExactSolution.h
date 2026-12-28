#ifndef STOKES_EXACT_SOLUTION_H
#define STOKES_EXACT_SOLUTION_H

// Manufactured solution of the Stokes (density = 0) and Navier-Stokes problems on the unit square/cube:
//     rho (u.grad) u - mu Laplacian(u) + grad p = f,   div u = 0,   u = 0 on the boundary.
//
// Velocity: divergence free, derived from phi(x) = prod_d sin^2(pi x_d), which vanishes with
// its gradient on the boundary:
//     2D: u = curl(phi)              = ( dphi/dy, -dphi/dx )
//     3D: u = curl(phi, phi, phi)    = ( dphi/dy - dphi/dz, dphi/dz - dphi/dx, dphi/dx - dphi/dy )
// i.e. u_i = sum_a C_ia dphi/dx_a with a constant antisymmetric-like matrix C.
// Pressure: p = sin(pi x) cos(pi y) [cos(pi z)].
//
// The exact solution follows the convention of Stokes/MixedStokes::ComputeError:
// u = (velocity, pressure) and gradU = (grad velocity; grad pressure), gradU(i,j) = du_i/dx_j.

#include "DataTypes.h"
#include <cmath>

namespace StokesConvergence {

template<int DIM>
struct StokesSolution {
    REAL viscosity = 1.;
    REAL density = 0.;   // density of the convective term (0: Stokes problem)

    // C_ia: u_i = sum_a C_ia dphi/dx_a
    static constexpr int C(int i, int a){
        if (DIM == 2){
            const int c[2][2] = {{0, 1}, {-1, 0}};
            return c[i][a];
        }
        const int c[3][3] = {{0, 1, -1}, {-1, 0, 1}, {1, -1, 0}};
        return c[i][a];
    }

    // n-th derivative of g(t) = sin^2(pi t), n = 0..3
    static REAL g(int n, REAL t){
        const REAL w = M_PI;
        switch (n){
        case 0: return std::sin(w*t)*std::sin(w*t);
        case 1: return w*std::sin(2.*w*t);
        case 2: return 2.*w*w*std::cos(2.*w*t);
        default: return -4.*w*w*w*std::sin(2.*w*t);
        }
    }

    // Partial derivative of phi with multi-index alpha
    static REAL D(const VecDouble &x, const int alpha[DIM]){
        REAL v = 1.;
        for (int d = 0; d < DIM; d++) v *= g(alpha[d], x[d]);
        return v;
    }

    // D with the multi-index e_a + e_b + e_c (-1 skips an entry)
    static REAL Dabc(const VecDouble &x, int a, int b = -1, int c = -1){
        int alpha[DIM] = {};
        for (int e : {a, b, c}) if (e >= 0) alpha[e]++;
        return D(x, alpha);
    }

    static REAL Pressure(const VecDouble &x, REAL grad[DIM]){
        REAL s = std::sin(M_PI*x[0]), cx = std::cos(M_PI*x[0]);
        REAL cy = std::cos(M_PI*x[1]), sy = std::sin(M_PI*x[1]);
        REAL cz = 1., sz = 0.;
        if (DIM == 3){
            cz = std::cos(M_PI*x[2]);
            sz = std::sin(M_PI*x[2]);
        }
        grad[0] = M_PI*cx*cy*cz;
        grad[1] = -M_PI*s*sy*cz;
        if (DIM == 3) grad[2] = -M_PI*s*cy*sz;
        return s*cy*cz;
    }

    /// u = (velocity, pressure), gradU = (grad velocity; grad pressure)
    void Exact(const VecDouble &x, VecDouble &u, MatrixDouble &gradU) const {
        for (int i = 0; i < DIM; i++){
            u[i] = 0.;
            for (int b = 0; b < DIM; b++) gradU(i,b) = 0.;
            for (int a = 0; a < DIM; a++){
                if (C(i,a) == 0) continue;
                u[i] += C(i,a)*Dabc(x,a);
                for (int b = 0; b < DIM; b++) gradU(i,b) += C(i,a)*Dabc(x,a,b);
            }
        }
        REAL gp[DIM];
        u[DIM] = Pressure(x, gp);
        for (int b = 0; b < DIM; b++) gradU(DIM,b) = gp[b];
    }

    /// Traction t = sigma n = (mu (grad u + grad u^T) - p I) n on a boundary with outward normal n,
    /// the natural boundary condition of the Stokes and MixedStokes weak forms
    void Traction(const VecDouble &x, const REAL n[DIM], VecDouble &t) const {
        VecDouble u(DIM+1);
        MatrixDouble G(DIM+1,DIM);
        Exact(x, u, G);
        for (int i = 0; i < DIM; i++){
            t[i] = -u[DIM]*n[i];
            for (int j = 0; j < DIM; j++) t[i] += viscosity*(G(i,j) + G(j,i))*n[j];
        }
    }

    /// Body force f = rho (u.grad) u - mu Laplacian(u) + grad p
    void Force(const VecDouble &x, VecDouble &f) const {
        REAL gp[DIM];
        Pressure(x, gp);
        VecDouble u(DIM+1);
        MatrixDouble G(DIM+1,DIM);
        if (density != 0.) Exact(x, u, G);
        for (int i = 0; i < DIM; i++){
            REAL lap = 0.;
            for (int a = 0; a < DIM; a++){
                if (C(i,a) == 0) continue;
                for (int d = 0; d < DIM; d++) lap += C(i,a)*Dabc(x,a,d,d);
            }
            f[i] = -viscosity*lap + gp[i];
            if (density != 0.) for (int j = 0; j < DIM; j++) f[i] += density*G(i,j)*u[j];
        }
    }
};

} // namespace StokesConvergence

#endif
