/**
 * @file matrix_utils.h
 * @brief Matrix and vector utility declarations for full-order observer module
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Matrix/Vector types, identity, determinant, trace, inverse
 *   L3: Linear space operations (add, scale, multiply)
 *   L5: LU decomposition, Kronecker product, Lyapunov solver, Householder
 *
 * Reference: Golub & Van Loan (2013), Strang (2005)
 */

#ifndef MINI_FOO_MATRIX_UTILS_H
#define MINI_FOO_MATRIX_UTILS_H

#include "observer_types.h"

#ifdef __cplusplus
extern "C" {
#endif

Matrix *matrix_create(int rows, int cols);
Matrix *matrix_create_from_data(int rows, int cols, double *data, int owns);
Matrix *matrix_create_copy(const Matrix *m);
Matrix *matrix_create_identity(int n);
Matrix *matrix_create_zero(int n);
void matrix_free(Matrix *m);
double matrix_get(const Matrix *m, int row, int col);
void matrix_set(Matrix *m, int row, int col, double value);
int matrix_is_square(const Matrix *m);
int matrix_is_symmetric(const Matrix *m, double tol);
int matrix_rows(const Matrix *m);
int matrix_cols(const Matrix *m);
void matrix_fill(Matrix *m, double value);
Matrix *matrix_submatrix(const Matrix *m, int r0, int c0, int rows, int cols);
int matrix_add(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_subtract(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_scale(const Matrix *A, double alpha, Matrix *C);
int matrix_transpose(const Matrix *A, Matrix *C);
int matrix_transpose_inplace(Matrix *A);
double matrix_trace(const Matrix *A);
double matrix_determinant(Matrix *A);
double matrix_norm_frobenius(const Matrix *A);
double matrix_norm_inf(const Matrix *A);
double matrix_norm_1(const Matrix *A);
double matrix_cond_estimate(const Matrix *A);
int matrix_solve(Matrix *A, Vector *b, Vector *x);
int matrix_inverse(Matrix *A, Matrix *Ainv);
int matrix_lu_decomposition(Matrix *A, int *pivots);
int matrix_lu_solve(const Matrix *LU, const int *pivots, Vector *b);
int matrix_vector_multiply(const Matrix *A, const Vector *x, Vector *y);
int matrix_vector_multiply_transpose(const Matrix *A, const Vector *x, Vector *y);
int matrix_charpoly(Matrix *A, double *coeffs);
int matrix_poly_eval(const Matrix *A, const double *coeffs, int deg, Matrix *result);
int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C);
Vector *matrix_vectorize(const Matrix *A);
Matrix *matrix_unvectorize(const Vector *v, int rows, int cols);
int matrix_lyapunov_solve(const Matrix *A, const Matrix *Q, Matrix *X);
void householder_vector(Vector *x, double *beta);
int householder_apply_left(const Vector *v, double beta, Matrix *A, int col_start);
int householder_apply_right(const Vector *v, double beta, Matrix *A, int row_start);
void matrix_print(const Matrix *m, const char *label);
void matrix_fprint(FILE *fp, const Matrix *m, const char *label);
int matrix_equal(const Matrix *A, const Matrix *B, double tol);

#ifdef __cplusplus
}
#endif

#endif
