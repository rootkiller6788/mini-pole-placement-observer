/**
 * @file mimo_pp_utilities.h
 * @brief Matrix and Linear Algebra Utilities for MIMO Pole Placement
 *
 * Provides all linear algebra operations needed by pole placement
 * algorithms: matrix multiplication, decomposition, eigenvalue
 * computation, and specialized operations.
 *
 * L3: Complete matrix algebra type system and operations
 * L5: Numerical linear algebra implementations
 *
 * Course: MIT 6.241, Stanford ENGR207B, Berkeley ME232
 */

#ifndef MIMO_PP_UTILITIES_H
#define MIMO_PP_UTILITIES_H

#include "mimo_pp_types.h"
#include <stddef.h>

/* === L3: Matrix allocation and lifecycle ======================= */

Matrix*  matrix_alloc(int rows, int cols);
void     matrix_free(Matrix *A);
Matrix*  matrix_copy(const Matrix *A);
Matrix*  matrix_identity(int n);
Matrix*  matrix_zeros(int rows, int cols);
void     matrix_set(Matrix *A, int i, int j, double val);
double   matrix_get(const Matrix *A, int i, int j);
void     matrix_print(const Matrix *A, const char *name);

/* === L3: Basic matrix operations ================================ */

int  matrix_add(const Matrix *A, const Matrix *B, Matrix *C);
int  matrix_sub(const Matrix *A, const Matrix *B, Matrix *C);
int  matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C);
int  matrix_transpose(const Matrix *A, Matrix *At);
double matrix_frobenius_norm(const Matrix *A);
double matrix_trace(const Matrix *A);
int  matrix_scale(Matrix *A, double alpha);
int  matrix_axpy(double alpha, const Matrix *X, Matrix *Y);

/* Matrix-vector multiply: y = A*x (x and y are double arrays) */
int  matrix_vec_mult(const Matrix *A, const double *x, double *y);
int  matrix_vec_mult_add(const Matrix *A, const double *x, double beta, double *y);

/* Kronecker product: C = A ⊗ B, size (ar*br) × (ac*bc) */
int  matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C);

/* Hadamard (element-wise) product: C = A .* B */
int  matrix_hadamard(const Matrix *A, const Matrix *B, Matrix *C);

/* === L3: Matrix decompositions ================================== */

/* LU decomposition with partial pivoting: PA = LU */
int  matrix_lu_decomp(Matrix *A, LUDecomp *lu);

/* Solve Ax = b using pre-computed LU decomposition */
int  matrix_lu_solve(const LUDecomp *lu, const double *b, double *x);

/* QR decomposition via Householder reflections */
int  matrix_qr_decomp(const Matrix *A, QRDecomp *qr);

/* Solve Rx = b for upper triangular R */
int  matrix_triangular_solve_upper(const Matrix *R, const double *b, double *x);

/* Cholesky decomposition: A = L L^T (A must be symmetric positive definite) */
int  matrix_cholesky(const Matrix *A, Matrix *L);

/* Hessenberg reduction: H = Q^T A Q, H upper Hessenberg */
int  matrix_hessenberg(const Matrix *A, HessenbergForm *hess);

/* Real Schur decomposition via QR algorithm: A = Q T Q^T */
int  matrix_schur(const Matrix *A, SchurDecomp *schur);

/* Singular Value Decomposition: A = U S V^T */
int  matrix_svd(const Matrix *A, SVD *svd, double tol);

/* === L3: Matrix inverse and pseudoinverse ====================== */

int  matrix_inverse(const Matrix *A, Matrix *Ainv);
int  matrix_pseudoinverse(const Matrix *A, Matrix *Aplus, double tol);
int  matrix_inverse_2x2(const double A[4], double Ainv[4]);
int  matrix_inverse_3x3(const double A[9], double Ainv[9]);

/* === L3: Determinant and condition number ====================== */

double matrix_determinant(const Matrix *A);
double matrix_condition(const Matrix *A);
double matrix_condition_frobenius(const Matrix *A);
int    matrix_is_symmetric(const Matrix *A, double tol);
int    matrix_is_positive_definite(const Matrix *A, double tol);

/* === L3: Eigenvalue operations ================================= */

/* All eigenvalues via QR algorithm */
int  matrix_eigenvalues(const Matrix *A, Eigenvalues *eig);

/* Selected eigenvalues + eigenvectors via inverse iteration */
int  matrix_eigen(const Matrix *A, Eigenvalues *eig, Matrix *eigenvectors);

/* Sort eigenvalues by real part (ascending/descending) */
int  matrix_sort_eigenvalues(Eigenvalues *eig, int ascending);

/* === L3: Special matrix constructions ========================== */

/* Companion matrix from polynomial coefficients */
int  matrix_companion(const double *coeffs, int degree, Matrix *C);

/* Vandermonde matrix from eigenvalues */
int  matrix_vandermonde(const Eigenvalues *eig, Matrix *V);

/* Block diagonal matrix from list of blocks */
int  matrix_block_diag(const Matrix **blocks, int n_blocks, Matrix *B);

/* Sylvester matrix for two polynomials */
int  matrix_sylvester_poly(const double *coeffs_a, int deg_a,
                            const double *coeffs_b, int deg_b, Matrix *S);

/* Cauchy matrix C_ij = 1/(x_i + y_j) */
int  matrix_cauchy(const double *x, const double *y, int n, Matrix *C);

/* Hilbert matrix H_ij = 1/(i+j-1) */
Matrix* matrix_hilbert(int n);

/* === L3: Vector operations ===================================== */

double vector_dot(const double *a, const double *b, int n);
double vector_norm2(const double *v, int n);
double vector_norm_inf(const double *v, int n);
void   vector_normalize(double *v, int n);
void   vector_cross(const double a[3], const double b[3], double c[3]);
double vector_angle(const double *a, const double *b, int n);

/* Gram-Schmidt orthogonalization */
int  matrix_gram_schmidt(Matrix *A, Matrix *Q, Matrix *R);

/* Project vector onto subspace spanned by columns of basis */
int  vector_project_subspace(const double *v, const Matrix *basis,
                              double *projection, double *residual_norm);

/* Solve least-squares: min ||Ax - b||_2 via normal equations */
int  matrix_least_squares(const Matrix *A, const double *b, double *x);

/* === L5: MIMO-specific utilities =============================== */

/* Extract submatrix (rows r1..r2, cols c1..c2) */
int  matrix_submatrix(const Matrix *A, int r1, int r2, int c1, int c2, Matrix *B);

/* Reshape matrix (same data, new dimensions) */
int  matrix_reshape(const Matrix *A, int new_rows, int new_cols, Matrix *B);

/* Kronecker sum: A ⊕ B = A⊗I + I⊗B */
int  matrix_kronecker_sum(const Matrix *A, const Matrix *B, Matrix *C);

/* Vec operator: stack columns of A into vector */
int  matrix_vec(const Matrix *A, double *v);

/* Checkcontrollability of (A,B) via controllability matrix rank */
bool mimo_check_controllability(const MimoSystem *sys, double tol);

/* Compute transmission zeros of MIMO system */
int  mimo_transmission_zeros(const MimoSystem *sys, Eigenvalues *zeros);

/* Scale system for numerical conditioning */
int  mimo_scale_system(MimoSystem *sys);

#endif /* MIMO_PP_UTILITIES_H */