#ifndef EIGEN_SPMATRIX_H
#define EIGEN_SPMATRIX_H
#include "MatrixType.h"
#include "SparseEigen.h"
#include "DataTypes.h"

#include <vector>

/// Sparse matrix stored with Eigen.

class EigenSpMatrix : public MatrixType
{
protected:
    SparseMat     fMatrix;
    MatrixDouble  fSolution;
    MatrixDouble  fRhs;

    /// Matrix contributions not yet added to fMatrix
    std::vector<Eigen::Triplet<REAL>> fTriplets;

    /// Adds the pending triplets to fMatrix and releases them
    void FlushTriplets();

public:
    EigenSpMatrix(int rows, int cols);

    ~EigenSpMatrix();

    void AddValueMatrix(int &row, int &col, REAL &val);
    void PutValueMatrix(int &row, int &col, REAL &val);
    REAL GetValueMatrix(int &row, int &col);

    void AddValueRhs(int &row, REAL &val);
    void PutValueRhs(int &row, REAL &val);
    REAL GetValueRhs(int &row);

    void AddValueSolution(int &row, REAL &val);
    void PutValueSolution(int &row, REAL &val);
    REAL GetValueSolution(int &row);
    
    /// Assembled matrix (pending triplets are added first)
    virtual SparseMat &Matrix(){FlushTriplets(); return fMatrix;}
    virtual MatrixDouble &Rhs(){return fRhs;}
    virtual MatrixDouble &Solution(){return fSolution;}
    
    void ZeroMatrix() override;

    void ReserveMatrixEntries(std::size_t nEntries) override;

    void MatVecAssemble() override;
    void MatAssemble() override;
    void ZeroRhs() override;
    void ZeroSolution() override;

    void PrintMatrix() override;
    void PrintRhs() override;
    void PrintSolution() override;

    REAL SolutionNorm() override;

};




#endif
