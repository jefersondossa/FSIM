//------------------------------------------------------------------------------
// Shared tools of the global-local (MEFG-GL) convergence studies:
//   examples/ChapaLConvergence.cpp  (L-shaped plate, Williams singular solution)
//   examples/BubbleConvergence.cpp  (unit square, smooth "bubble" solution)
//
//   - PressureSpace / CreatePressureMesh : pressure space of the mixed (u-p)
//     formulation (hierarchical, order and continuity chosen by the user);
//   - StrainEnergy  : U = 1/2 sol.rhs, as in mef.cpp, mefgGlobalLocal.cpp, ...;
//   - SolveAndEvaluate, PrintTable, WriteCSV : solution, error norms, strain
//     energy, relative strain energy error |U_h - U_ref|/|U_ref| and rates.
//------------------------------------------------------------------------------
#ifndef GlobalLocalConvergence_H
#define GlobalLocalConvergence_H

#include "GeoMesh.h"
#include "CompMesh.h"
#include "LinearAnalysis.h"
#include "VTUGenerator.h"
#include "L2Projection.h"
#include "EigenSpMatrix.h"
#ifdef HAS_PETSC
#include "PETScMatrix.h"
#endif

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace GLConv {

namespace fs = std::filesystem;

inline REAL NaN(){ return std::nan(""); }

//------------------------------------------------------------------------------
// Pressure space of the mixed formulation
//------------------------------------------------------------------------------
struct PressureSpace {
    int order = 1;              ///< polynomial order (hierarchical shape functions)
    bool disconnected = true;   ///< true: discontinuous between elements

    std::string Describe() const {
        if (order == 0) return "order 0 (constant per element, discontinuous)";
        return "order " + std::to_string(order) + (disconnected ? ", discontinuous" : ", continuous");
    }
};

/// Reads pOrder / pDisc. Returns true when the key is a pressure option.
inline bool ParsePressureOption(const std::string &key, const std::string &val, PressureSpace &ps){
    if (key == "pOrder"){ ps.order = std::stoi(val); return true; }
    if (key == "pDisc"){ ps.disconnected = (std::stoi(val) != 0); return true; }
    return false;
}

/// Checks the pressure space; prints a warning when it is known to violate the
/// inf-sup condition with displacements of order dispOrder. Returns false if invalid.
inline bool CheckPressureSpace(const PressureSpace &ps, int dispOrder){
    if (ps.order < 0){ std::cerr << "pOrder must be >= 0\n"; return false; }
    if (ps.order == 0 && !ps.disconnected){
        std::cout << "Note: pOrder = 0 is always discontinuous (one constant per element); pDisc ignored.\n";
    }
    if (ps.order >= dispOrder){
        std::cout << "Warning: pressure order (" << ps.order << ") >= displacement order (" << dispOrder
                  << "). The u-p pair does not satisfy the inf-sup condition: expect spurious"
                     " pressure modes, mainly for nu -> 0.5.\n";
    }
    return true;
}

/// Builds the pressure mesh (hierarchical shape functions) on gmesh.
/// domainMats: domain materials; boundaryMats: every other material of the
/// displacement mesh (the mixed mesh pairs the elements of both spaces, so both
/// must contain the same elements). The boundary materials get a homogeneous
/// Neumann condition, which contributes nothing.
inline CompMesh *CreatePressureMesh(GeoMesh *gmesh, const std::vector<int> &domainMats,
                                    const std::vector<int> &boundaryMats, const PressureSpace &ps){
    CompMesh *cmesh = new CompMesh(gmesh, ApproxType::EHierarquic);
    cmesh->SetDefaultOrder(ps.order);
    for (int mat : domainMats) cmesh->InsertMaterial(new WeakForm(mat, 1));
    MatrixDouble val1(1,1); val1.setZero();
    VecDouble val2(1); val2.setZero();
    for (int mat : boundaryMats){
        cmesh->InsertMaterial(new L2Projection(mat, 1, BoundaryConditionType::kNeumann, val1, val2));
    }
    if (ps.disconnected) cmesh->CreateDisconnectedElements();
    cmesh->AutoBuild();
    return cmesh;
}

//------------------------------------------------------------------------------
// Results
//------------------------------------------------------------------------------
struct ModelResult {
    int ndof = 0;
    VecDouble errors = VecDouble::Zero(4);
    REAL energy = NaN();        ///< strain energy U = 1/2 sol.rhs (NaN: not computed)
};

struct RunResult {
    int eG = 0, eL = 0;
    int nEnrichedConnects = 0;
    REAL effectiveBuffer = NaN();          ///< buffer zone actually obtained (bubble study)
    ModelResult global;
    std::vector<ModelResult> local;        ///< one per global-local iteration
    std::vector<ModelResult> enriched;     ///< one per global-local iteration
};

inline std::vector<std::string> ErrorNames(const std::string &form){
    if (form == "elast") return {"L2(u)", "Energy", "L2(sigma)", "H1semi(u)"};
    return {"L2(u)", "L2(p)", "H1semi(u)", "L2(div u)"};
}

/// Strain energy U = 1/2 sol.rhs (as in the base examples mef.cpp, mefgGlobalLocal.cpp).
/// Valid when the Dirichlet conditions are homogeneous: the penalty terms then do no
/// work. In the mixed formulation the pressure rows of rhs are zero and
/// sol.rhs = u.A.u + p.C.p = 2U as well.
inline REAL StrainEnergy(Analysis &an){
#ifdef HAS_PETSC
    if (auto *pm = dynamic_cast<PETScMatrix *>(an.GlobalMatrix())){
        // Same as elastSmooth.cpp
        Vec sol = pm->Solution();
        Vec rhs = pm->Rhs();
        REAL e = 0.;
        VecDot(sol, rhs, &e);
        return 0.5 * e;
    }
#endif
    if (auto *em = dynamic_cast<EigenSpMatrix *>(an.GlobalMatrix())){
        VecDouble sol = em->Solution();
        VecDouble rhs = em->Rhs();
        return 0.5 * sol.dot(rhs);
    }
    return NaN();
}

/// Relative strain energy error |U - Uref| / |Uref| (NaN if not available)
inline REAL EnergyError(REAL U, REAL Uref){
    if (!std::isfinite(U) || !std::isfinite(Uref) || Uref == 0.) return NaN();
    return std::abs(U - Uref) / std::abs(Uref);
}

/// Solves, evaluates the error norms and (if computeEnergy) the strain energy.
/// vtkFile empty: no .vtu output.
inline ModelResult SolveAndEvaluate(CompMesh *cmesh, SolverType solver, const std::string &label,
                                    const std::string &form, bool computeEnergy, REAL Uref,
                                    const std::string &vtkFile){
    LinearAnalysis an(cmesh, solver);
    an.Run();

    ModelResult res;
    an.PostProcessError(res.errors);

    EigenSpMatrix *spMat = dynamic_cast<EigenSpMatrix *>(an.GlobalMatrix());
    res.ndof = spMat ? static_cast<int>(spMat->Solution().rows()) : cmesh->NGlobalDOF();
    if (computeEnergy) res.energy = StrainEnergy(an);

    auto names = ErrorNames(form);
    std::cout << "  [" << label << "] ndof = " << res.ndof << std::scientific << std::setprecision(4);
    for (int k = 0; k < 4; k++) std::cout << "  " << names[k] << " = " << res.errors[k];
    if (computeEnergy){
        std::cout << std::setprecision(10) << "  U = " << res.energy;
        REAL eU = EnergyError(res.energy, Uref);
        if (std::isfinite(eU)) std::cout << std::setprecision(4) << "  eU = " << eU;
    }
    std::cout << std::defaultfloat << std::endl;

    if (!vtkFile.empty()){
        std::vector<std::string> scalars, vectors = {"Displacement"};
        // The enriched weak forms only post-process the displacement
        if (label.rfind("enriched", 0) != 0){
            if (form == "elast") scalars = {"SigmaX", "SigmaY", "TauXY"};
            else scalars = {"Pressure"};
        }
        cmesh->ClearGraphMesh();
        VTUGenerator::PrintResults(cmesh, vtkFile, scalars, vectors);
    }
    return res;
}

//------------------------------------------------------------------------------
// Convergence tables
//------------------------------------------------------------------------------

/// Data of a study needed by the tables: mesh size of the global (hG) and of the
/// local (hL) meshes as functions of the refinement parameter, and the reference
/// strain energy.
struct StudyInfo {
    std::function<REAL (int)> hG;
    std::function<REAL (int)> hL;
    REAL Uref = NaN();
};

/// Convergence rate between two runs: log(e1/e0)/log(h1/h0). NaN when h does not change.
inline REAL Rate(REAL e0, REAL e1, REAL h0, REAL h1){
    if (!(e0 > 0.) || !(e1 > 0.) || std::abs(h1/h0 - 1.) < 1.e-12) return NaN();
    return std::log(e1/e0) / std::log(h1/h0);
}

/// Mesh sizes (previous, current) used for the rate between two runs: hG for the
/// global model, hL for the local one. For the enriched model, hL when the local
/// mesh changes between the two runs, hG otherwise (local mesh fixed).
inline std::pair<REAL,REAL> RateMeshSizes(const std::string &model, const RunResult &prev,
                                          const RunResult &cur, const StudyInfo &info){
    const bool useGlobal = (model == "global") || (model == "enriched" && prev.eL == cur.eL);
    if (useGlobal) return {info.hG(prev.eG), info.hG(cur.eG)};
    return {info.hL(prev.eL), info.hL(cur.eL)};
}

inline const ModelResult &ResultOf(const RunResult &run, const std::string &model){
    if (model == "global") return run.global;
    if (model == "local")  return run.local.back();
    return run.enriched.back();
}

inline void PrintRate(REAL rate){
    if (std::isnan(rate)) std::cout << std::setw(7) << "-";
    else std::cout << std::setw(7) << std::fixed << std::setprecision(2) << rate << std::defaultfloat;
}

inline void PrintTable(const std::string &form, const std::string &model,
                       const std::vector<RunResult> &runs, const StudyInfo &info){
    auto names = ErrorNames(form);

    std::cout << "\n" << form << " - " << model << "\n";
    std::cout << std::setw(5) << "eG" << std::setw(5) << "eL" << std::setw(9) << "ndof";
    for (auto &n : names) std::cout << std::setw(13) << n << std::setw(7) << "rate";
    std::cout << std::setw(19) << "U" << std::setw(13) << "eU(rel)" << std::setw(7) << "rate" << "\n";

    for (size_t r = 0; r < runs.size(); r++){
        const ModelResult &res = ResultOf(runs[r], model);
        std::pair<REAL,REAL> h = {1., 1.};
        if (r > 0) h = RateMeshSizes(model, runs[r-1], runs[r], info);

        std::cout << std::setw(5) << runs[r].eG << std::setw(5) << runs[r].eL << std::setw(9) << res.ndof;
        for (int k = 0; k < 4; k++){
            std::cout << std::setw(13) << std::scientific << std::setprecision(4) << res.errors[k] << std::defaultfloat;
            PrintRate(r > 0 ? Rate(ResultOf(runs[r-1], model).errors[k], res.errors[k], h.first, h.second) : NaN());
        }

        // Strain energy and its relative error
        const REAL eU = EnergyError(res.energy, info.Uref);
        if (std::isfinite(res.energy))
            std::cout << std::setw(19) << std::scientific << std::setprecision(10) << res.energy << std::defaultfloat;
        else std::cout << std::setw(19) << "-";
        if (std::isfinite(eU))
            std::cout << std::setw(13) << std::scientific << std::setprecision(4) << eU << std::defaultfloat;
        else std::cout << std::setw(13) << "-";
        PrintRate(r > 0 ? Rate(EnergyError(ResultOf(runs[r-1], model).energy, info.Uref), eU, h.first, h.second) : NaN());
        std::cout << "\n";
    }
}

/// Writes all models and iterations of a formulation. params: constant columns
/// (name, value) written first in every line.
inline void WriteCSV(const fs::path &file, const std::string &form, const std::vector<RunResult> &runs,
                     const StudyInfo &info, const std::vector<std::pair<std::string, std::string>> &params){
    std::ofstream csv(file);
    auto names = ErrorNames(form);
    csv << "formulation";
    for (auto &p : params) csv << "," << p.first;
    csv << ",eG,eL,hG,hL,enrichedConnects,effectiveBuffer,model,iteration,ndof";
    for (auto &n : names) csv << "," << n;
    csv << ",U,Uref,eU_rel\n" << std::setprecision(12);

    auto line = [&](const RunResult &run, const std::string &model, int it, const ModelResult &res){
        csv << form;
        for (auto &p : params) csv << "," << p.second;
        csv << "," << run.eG << "," << run.eL << "," << info.hG(run.eG) << "," << info.hL(run.eL) << ","
            << run.nEnrichedConnects << "," << run.effectiveBuffer << "," << model << "," << it << "," << res.ndof;
        for (int k = 0; k < 4; k++) csv << "," << res.errors[k];
        csv << "," << res.energy << "," << info.Uref << "," << EnergyError(res.energy, info.Uref) << "\n";
    };
    for (auto &run : runs){
        line(run, "global", 0, run.global);
        for (size_t it = 0; it < run.local.size(); it++)    line(run, "local", it+1, run.local[it]);
        for (size_t it = 0; it < run.enriched.size(); it++) line(run, "enriched", it+1, run.enriched[it]);
    }
    std::cout << "\nResults written to " << file.string() << std::endl;
}

//------------------------------------------------------------------------------
// Quadrature used to compute reference strain energies
//------------------------------------------------------------------------------

/// Composite 5-point Gauss-Legendre rule on [a,b] with nSub sub-intervals:
/// returns the points and weights.
inline void CompositeGauss(REAL a, REAL b, int nSub, std::vector<REAL> &x, std::vector<REAL> &w){
    static const REAL gp[5] = {-0.906179845938663992797627, -0.538469310105683091036314, 0.,
                                0.538469310105683091036314,  0.906179845938663992797627};
    static const REAL gw[5] = { 0.236926885056189087514264,  0.478628670499366468041292,
                                0.568888888888888888888889,
                                0.478628670499366468041292,  0.236926885056189087514264};
    x.clear(); w.clear();
    const REAL h = (b - a) / nSub;
    for (int s = 0; s < nSub; s++){
        const REAL c = a + (s + 0.5) * h;
        for (int q = 0; q < 5; q++){
            x.push_back(c + 0.5 * h * gp[q]);
            w.push_back(0.5 * h * gw[q]);
        }
    }
}

/// Parses "a,b,c" into integers
inline std::vector<int> ParseIntList(const std::string &s){
    std::vector<int> v;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) if (!item.empty()) v.push_back(std::stoi(item));
    return v;
}

/// Pairs the refinement lists run by run (a list with one value is broadcast)
/// and checks that eL is a positive multiple of eG (nested meshes).
inline bool PairRefinementLists(std::vector<int> &eG, std::vector<int> &eL){
    const size_t nRuns = std::max(eG.size(), eL.size());
    if (eG.empty() || eL.empty() ||
        (eG.size() != nRuns && eG.size() != 1) || (eL.size() != nRuns && eL.size() != 1)){
        std::cerr << "eG and eL must have the same number of values (or a single one)\n";
        return false;
    }
    if (eG.size() == 1) eG.assign(nRuns, eG[0]);
    if (eL.size() == 1) eL.assign(nRuns, eL[0]);
    for (size_t i = 0; i < nRuns; i++){
        if (eG[i] <= 0 || eL[i] <= 0 || eL[i] % eG[i] != 0){
            std::cerr << "Run " << i << ": eL (" << eL[i] << ") must be a positive multiple of eG ("
                      << eG[i] << "): the local mesh must be nested in the global one.\n";
            return false;
        }
    }
    return true;
}

} // namespace GLConv

#endif
