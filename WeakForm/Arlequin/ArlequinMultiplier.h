#ifndef ARLEQUINMULTIPLIER_H
#define ARLEQUINMULTIPLIER_H

#include <functional>
#include "WeakForm.h"

/// @brief Weak form of the Lagrange multiplier mesh of the Arlequin method (see Mesh/Arlequin.h).
/// It does not contribute to the system (the coupling terms are assembled by
/// Arlequin::AssembleCoupling): it only post-processes the multiplier field, for the .vtu files.
/// Variables: "Multiplier" (nstate components), "MultiplierDerivative" (vector, first state) and,
/// if an exact multiplier was given, "ExactMultiplier" and "MultiplierError" (first state)
class ArlequinMultiplier : public WeakForm {
public:
    using ExactFunction = std::function<REAL(const VecDouble &)>;

    ArlequinMultiplier(int matid, int dim, int nstate);

    /// @brief Exact multiplier (first state), for the post-processing
    void SetExactMultiplier(const ExactFunction &exact) { fExact = exact; }
    const ExactFunction &ExactMultiplier() const { return fExact; }

    int VariableIndex(const std::string &name) const override;
    int NSolutionVariables(int var) const override;
    void Solution(IntPointData &data, int var, VecDouble &Sol) override;

private:
    ExactFunction fExact;
};

#endif
