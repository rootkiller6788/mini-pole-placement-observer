#ifndef MATRIX_UTILS_H
#define MATRIX_UTILS_H

/**
 * @file matrix_utils.h
 * @brief Linear Algebra Utilities for Duality Theory
 *
 * Provides the matrix operations needed across all duality modules:
 * matrix multiplication, transpose, inverse, eigenvalue computation,
 * linear system solving, QR decomposition, and Schur decomposition.
 *
 * Knowledge points:
 *   L3: Linear algebra as the mathematical foundation of duality
 *   L5: QR algorithm for eigenvalues
 *   L5: Schur decomposition for Hamiltonian matrices
 *   L5: Matrix exponential and integration
 */

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   Core Matrix Operations
   ==================================================================== */

/** Matrix multiplication: C = alpha*A*B + beta*C, C is m×k, A is m×n, B is n×k */
void mat_mult(int m, int n, int k,
              const double *A, const double *B, double *C,
              double alpha, double beta);

/** Matrix-vector multiplication: y = alpha*A*x + beta*y */
void mat_vec_mult(int m, int n, const double *A, const double *x,
                  double *y, double alpha, double beta);

/** Matrix transpose: B = A^T (A is m×n, B is n×m) */
void mat_transpose(int m, int n, const double *A, double *B);

/** Matrix copy: dst = src (both m×n) */
void mat_copy(int m, int n, const double *src, double *dst);

/** Set matrix to zero (m×n) */
void mat_zero(int m, int n, double *A);

/** Set matrix to identity (n×n) */
void mat_identity(int n, double *A);

/** Frobenius norm: ||A||_F = √(∑ a_ij²) */
double mat_frobenius_norm(int m, int n, const double *A);

/** 2-norm (spectral norm): ||A||_2 = σ_max(A) */
double mat_spectral_norm(int m, int n, const double *A);

/** Matrix trace: tr(A) = ∑ a_ii */
double mat_trace(int n, const double *A);

/** Matrix determinant (via LU decomposition) */
double mat_determinant(int n, const double *A);

/** Check if matrix is symmetric: A == A^T */
bool mat_is_symmetric(int n, const double *A);

/** Check if matrix is positive definite (Cholesky attempt) */
bool mat_is_positive_definite(int n, const double *A);

/** Condition number estimate: κ(A) = ||A|| * ||A^{-1}|| */
double mat_condition_number(int n, const double *A);

/* ====================================================================
   Linear System Solvers
   ==================================================================== */

/** Solve A x = b (A is n×n, b is n×1, x is n×1). Returns 0 on success. */
int linear_solve(int n, const double *A, const double *b, double *x);

/** Solve A X = B (A is n×n, B is n×k, X is n×k). Returns 0 on success. */
int linear_solve_multi(int n, int k, const double *A, const double *B, double *X);

/** Compute matrix inverse A^{-1} via LU decomposition */
int mat_inverse(int n, const double *A, double *Ainv);

/** Compute pseudo-inverse via SVD */
int mat_pinv(int m, int n, const double *A, double *Aplus, double tolerance);

/* ====================================================================
   Eigenvalue Computation
   ==================================================================== */

/**
 * @brief Compute eigenvalues of a real matrix using the QR algorithm.
 *
 * For real matrices, eigenvalues appear as real numbers or complex
 * conjugate pairs. The QR algorithm with Wilkinson shifts converges
 * to the real Schur form.
 *
 * Returns 0 on success. eig_real and eig_imag must be pre-allocated
 * arrays of length n.
 */
int eigen_decompose(int n, const double *A,
                    double *eig_real, double *eig_imag,
                    int *max_iter, double tolerance);

/**
 * @brief Check if A is Hurwitz (all eigenvalues have negative real parts).
 */
bool is_hurwitz(int n, const double *A);

/**
 * @brief Check if A is Schur stable (all eigenvalues inside unit circle).
 */
bool is_schur_stable(int n, const double *A);

/* ====================================================================
   QR Decomposition
   ==================================================================== */

/** QR decomposition: A = Q * R (A is m×n, Q is m×m, R is m×n) */
int qr_decompose(int m, int n, const double *A, double *Q, double *R);

/** Compute numerical rank via QR with column pivoting */
int matrix_rank(int m, int n, const double *A, double tolerance);

/* ====================================================================
   Schur Decomposition
   ==================================================================== */

/**
 * @brief Real Schur decomposition: A = U T U^T
 *
 * T is quasi-upper triangular (1×1 or 2×2 blocks on diagonal).
 * 2×2 blocks correspond to complex conjugate eigenvalue pairs.
 * U is orthogonal: U^T U = I.
 */
int schur_decompose(int n, const double *A, double *T, double *U);

/* ====================================================================
   Lyapunov and Sylvester Equations
   ==================================================================== */

/**
 * @brief Solve continuous-time Lyapunov equation: A X + X A^T + Q = 0
 *
 * Uses Bartels-Stewart algorithm via real Schur decomposition.
 * Assumes A is Hurwitz for a unique solution.
 */
int lyapunov_solve_ct(int n, const double *A, const double *Q, double *X);

/**
 * @brief Solve discrete-time Lyapunov equation: A X A^T - X + Q = 0
 */
int lyapunov_solve_dt(int n, const double *A, const double *Q, double *X);

/**
 * @brief Solve Sylvester equation: A X + X B = C
 *
 * A is m×m, B is n×n, X and C are m×n.
 */
int sylvester_solve(int m, int n,
                    const double *A, const double *B, const double *C,
                    double *X);

/* ====================================================================
   Matrix Polynomial Evaluation
   ==================================================================== */

/**
 * @brief Evaluate matrix polynomial p(A) = Σ c_k A^k.
 *
 * c[0] + c[1]*A + c[2]*A^2 + ... + c[deg]*A^deg
 * Uses Horner's method: p(A) = c[0] + A*(c[1] + A*(c[2] + ... ))
 */
void mat_polynomial(int n, const double *A, const double *coeff, int deg,
                    double *result);

/* ====================================================================
   Characteristic Polynomial
   ==================================================================== */

/**
 * @brief Compute characteristic polynomial coefficients from eigenvalues.
 *
 * p(λ) = ∏(λ - λ_i) = λ^n + a_{n-1}λ^{n-1} + ... + a_1 λ + a_0
 * coeff[i] = a_i (coefficient of λ^i), coeff must be length n+1,
 * coeff[n] = 1 (leading coefficient).
 */
int char_poly_from_roots(int n, const double *roots_real,
                         const double *roots_imag, double *coeff);

/**
 * @brief Compute characteristic polynomial of a matrix via Leverrier's algorithm.
 */
int char_poly_leverrier(int n, const double *A, double *coeff);

/* ====================================================================
   Matrix Exponential
   ==================================================================== */

/**
 * @brief Matrix exponential: expm(A*t) using scaling and squaring.
 *
 * expm(A*t) = Σ (A*t)^k / k!
 * Used for computing Gramians via integration.
 */
int matrix_exponential(int n, const double *A, double t, double *expAt);

/* ====================================================================
   Utilities for Duality
   ==================================================================== */

/**
 * @brief Verify that two matrices are transposes of each other.
 *
 * Returns Frobenius norm of ||B - A^T||. Zero means perfect match.
 */
double verify_transpose(int m, int n, const double *A, const double *B);

#ifdef __cplusplus
}
#endif
#endif /* MATRIX_UTILS_H */
