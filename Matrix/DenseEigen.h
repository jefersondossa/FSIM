#ifndef DENSE_EIGEN
#define DENSE_EIGEN

#include <cmath>
#include <stdio.h>
#include <vector>
#include <functional>
#include <Eigen/Dense>
#include <iostream>
#include "config.h"

using namespace Eigen;

#ifdef REALfloat
typedef float REAL;
#endif // REALfloat
#ifdef REALdouble
typedef double REAL; //This is the default configuration
#endif // REALdouble
#ifdef REALlongdouble
typedef long double REAL;
#endif // REALlongdouble

/// @brief Matrix (2d tensor) of doubles
typedef Eigen::Matrix<REAL, -1, -1> MatrixDouble;
typedef Eigen::Matrix<REAL, 2, 2> Matrix2R;
/// @brief Matrix (2d tensor) of integers
typedef Eigen::MatrixXi MatrixInt;

/// @brief Vector (1d tensor) of integers
typedef Eigen::Matrix<int, Dynamic, 1> VecInt;
/// @brief Vector (1d tensor) of doubles
typedef Eigen::Matrix<REAL, -1, 1> VecDouble;
/// @brief Vector (1d tensor) of 3D vectors
typedef Eigen::Matrix<REAL, 3, 1> Vector3R;
/// @brief Vector (1d tensor) of booleans
typedef Eigen::Matrix<bool, Dynamic, 1>  VecBool;

/// @brief 3x3 matrix (e.g. plane constitutive matrix in Voigt notation)
typedef Eigen::Matrix<REAL, 3, 3> Matrix3R;

/// @brief Maximum number of columns of a StrainMatrix2D: 2 x (number of shape
/// functions), doubled for enriched (global-local) elements.
constexpr int kMaxStrainCols = 256;

/// @brief Strain-displacement matrix B of 2D problems: 3 rows (exx, eyy, gxy) and
/// a variable number of columns, up to kMaxStrainCols, stored on the stack.
typedef Eigen::Matrix<REAL, 3, Eigen::Dynamic, Eigen::ColMajor, 3, kMaxStrainCols> StrainMatrix2D;

/// @brief Row vector with the same capacity as StrainMatrix2D
typedef Eigen::Matrix<REAL, 1, Eigen::Dynamic, Eigen::RowMajor, 1, kMaxStrainCols> StrainRow2D;

/// @brief 6x6 matrix and 6x1 vector (3D constitutive matrix and strain/stress in Voigt notation)
typedef Eigen::Matrix<REAL, 6, 6> Matrix6R;
typedef Eigen::Matrix<REAL, 6, 1> Vector6R;

/// @brief Strain-displacement matrix B of 3D problems: 6 rows and up to
/// kMaxStrainCols columns (3 x number of shape functions), stored on the stack.
typedef Eigen::Matrix<REAL, 6, Eigen::Dynamic, Eigen::ColMajor, 6, kMaxStrainCols> StrainMatrix3D;

/// @brief Dynamic-size vector/matrix with capacity for small sizes (up to 3 / 3x3),
/// stored on the stack. Useful when the size depends on the dimension (1, 2 or 3).
typedef Eigen::Matrix<REAL, Eigen::Dynamic, 1, Eigen::ColMajor, 3, 1> SmallVecR;
typedef Eigen::Matrix<REAL, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor, 3, 3> SmallMatR;

void PrintMathematica(MatrixDouble &mat, std::string name);
void PrintMathematica(VecDouble &vec, std::string name);

#endif