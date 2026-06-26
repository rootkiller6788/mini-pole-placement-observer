/**
 * @file matrix.h
 * @brief Dense matrix data structure and core linear algebra operations
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Matrix/Vector data types, transpose, identity, determinant, trace, inverse
 *   L3: Linear space operations (add, scale, multiply), row/column operations
 *   L5: LU decomposition with partial pivoting, matrix solve, condition number estimate
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Horn & Johnson, Matrix Analysis (2nd Ed, 2012)
 *            Strang, Linear Algebra and Its Applications (4th Ed, 2005)
 *            Ogata, Modern Control Engineering (5th Ed, 2010)
 */

#ifndef MINI_SEP_PRINCIPLE_MATRIX_H
#define MINI_SEP_PRINCIPLE_MATRIX_H

#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Matrix and Vector Data Types
 * ========================================================================= */

/**
 * @brief Dense matrix stored in row-major order.
 *
 * For system x' = Ax + Bu, y = Cx:
 *   A (n×n) is the system matrix
 *   B (n×m) is the input matrix
 *   C (p×n) is the output matrix
 */
typedef struct {
    int     rows;
    int     cols;
    double *data;
    int     owns_data;
} Matrix;

/** @brief Vector type (single column matrix) */
typedef struct {
    int     size;
    double *data;
    int     owns_data;
} Vector;

/** @brief Complex number for eigenvalue computations */
typedef struct {
    double real;
    double imag;
} Complex;

/* =========================================================================
 * L1: Matrix Lifecycle
 * ========================================================================= */

Matrix *matrix_create(int rows, int cols);
Matrix *matrix_create_from_data(int rows, int cols, double *data, int owns);
Matrix *matrix_create_copy(const Matrix *m);
Matrix *matrix_create_identity(int n);
Matrix *matrix_create_zero(int n);
void matrix_free(Matrix *m);

/* =========================================================================
 * L1: Matrix Element Access
 * ========================================================================= */

double matrix_get(const Matrix *m, int row, int col);
void matrix_set(Matrix *m, int row, int col, double value);
double *matrix_ref(Matrix *m, int row, int col);

/* =========================================================================
 * L1: Matrix Properties
 * ========================================================================= */

int matrix_is_square(const Matrix *m);
int matrix_is_symmetric(const Matrix *m, double tol);
int matrix_rows(const Matrix *m);
int matrix_cols(const Matrix *m);
Matrix *matrix_submatrix(const Matrix *m, int r0, int c0, int rows, int cols);
void matrix_fill(Matrix *m, double value);

/* =========================================================================
 * L3: Matrix Arithmetic
 * ========================================================================= */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_subtract(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_scale(const Matrix *A, double alpha, Matrix *C);
int matrix_transpose(const Matrix *A, Matrix *C);
int matrix_transpose_inplace(Matrix *A);
double matrix_trace(const Matrix *A);
double matrix_determinant(Matrix *A);

/* =========================================================================
 * L1: Matrix Norms
 * ========================================================================= */

double matrix_norm_frobenius(const Matrix *A);
double matrix_norm_inf(const Matrix *A);
double matrix_norm_1(const Matrix *A);
double matrix_cond_estimate(const Matrix *A);

/* =========================================================================
 * L5: Linear System Solver — LU Decomposition
 * ========================================================================= */

int matrix_solve(Matrix *A, Vector *b, Vector *x);
int matrix_inverse(Matrix *A, Matrix *Ainv);
int matrix_lu_decomposition(Matrix *A, int *pivots);
int matrix_lu_solve(const Matrix *LU, const int *pivots, Vector *b);

/* =========================================================================
 * L3: Matrix-Vector Operations
 * ========================================================================= */

int matrix_vector_multiply(const Matrix *A, const Vector *x, Vector *y);
int matrix_vector_multiply_transpose(const Matrix *A, const Vector *x, Vector *y);

/* =========================================================================
 * L1/L5: Special Matrix Operations
 * ========================================================================= */

/**
 * @brief Compute characteristic polynomial coefficients of A.
 * Uses the Leverrier-Faddeev algorithm.
 * @param A   n×n matrix (modified internally)
 * @param coeffs Output of length n+1: coeffs[0]*λ^n + ... + coeffs[n] = det(λI - A)
 *               Note: coeffs[0] = 1 always
 */
int matrix_charpoly(Matrix *A, double *coeffs);

/**
 * @brief Evaluate polynomial p(A) for square matrix A.
 * Uses Horner's method with repeated matrix multiplication.
 * @param A     n×n matrix
 * @param coeffs Polynomial coefficients of length deg+1
 * @param deg   Degree of polynomial
 * @param result Output n×n matrix = coeffs[0]*A^deg + ... + coeffs[deg]*I
 */
int matrix_poly_eval(const Matrix *A, const double *coeffs, int deg, Matrix *result);

/**
 * @brief Kronecker product: C = A ⊗ B.
 * For A(m×n) and B(p×q), C is (mp)×(nq).
 * Used in solving Lyapunov equations via vectorization.
 */
int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C);

/**
 * @brief Vectorization: stack columns of A into a single vector.
 * @return Pointer to newly created Vector of length rows*cols
 */
Vector *matrix_vectorize(const Matrix *A);

/**
 * @brief Reshape vector back to matrix (column-major fill).
 */
Matrix *matrix_unvectorize(const Vector *v, int rows, int cols);

/* =========================================================================
 * Utility
 * ========================================================================= */

void matrix_print(const Matrix *m, const char *label);
void matrix_fprint(FILE *fp, const Matrix *m, const char *label);
int matrix_equal(const Matrix *A, const Matrix *B, double tol);

#ifdef __cplusplus
}
#endif

/* Include vector operations — declarations for Vector functions */
#include "vector.h"

#endif /* MINI_SEP_PRINCIPLE_MATRIX_H */
