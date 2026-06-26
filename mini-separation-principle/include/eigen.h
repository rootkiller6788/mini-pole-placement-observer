/**
 * @file eigen.h
 * @brief Eigenvalue computation — power iteration, QR algorithm, Hessenberg
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Eigenvalues/eigenvectors definition, characteristic polynomial
 *   L3: Eigendecomposition, spectral radius, Hurwitz/Schur stability
 *   L4: Gershgorin circle theorem for eigenvalue bounds
 *   L5: Power iteration, inverse iteration, QR algorithm, Hessenberg reduction
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Wilkinson, The Algebraic Eigenvalue Problem (1965)
 *            Parlett, The Symmetric Eigenvalue Problem (1998)
 */

#ifndef MINI_SEP_PRINCIPLE_EIGEN_H
#define MINI_SEP_PRINCIPLE_EIGEN_H

#include "matrix.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Eigenvalue Definitions
 * ========================================================================= */

/**
 * @brief Eigenvalue result: lambda = real + i*imag.
 * For real matrices, eigenvalues occur in complex conjugate pairs.
 */
typedef struct {
    int     n;           /* number of eigenvalues */
    Complex *values;     /* array of n eigenvalues */
} EigenResult;

/** @brief Free eigenvalue result */
void eigen_result_free(EigenResult *er);

/* =========================================================================
 * L5: Eigenvalue Computation Algorithms
 * ========================================================================= */

/**
 * @brief Compute eigenvalues of a real square matrix using the QR algorithm.
 *
 * Algorithm (L5): Reduce to upper Hessenberg form via Householder reflections,
 * then apply the Francis double-shift QR iteration to find all eigenvalues.
 * Complexity: O(n³).
 *
 * For symmetric matrices, all eigenvalues are real.
 * For non-symmetric matrices, complex pairs are returned.
 *
 * @param A  n×n square matrix (modified internally for workspace)
 * @return   EigenResult with n eigenvalues, or NULL on failure
 */
EigenResult *eigen_compute(Matrix *A);

/**
 * @brief Compute eigenvalues of a real symmetric matrix (specialized, faster).
 * Uses symmetric QR (tridiagonal reduction + implicit QL).
 * All eigenvalues are guaranteed real.
 */
EigenResult *eigen_compute_symmetric(Matrix *A);

/**
 * @brief Power iteration: find dominant eigenvalue and eigenvector.
 * x_{k+1} = A x_k / ||A x_k||, λ ≈ x^T A x / x^T x.
 *
 * Algorithm (L5): Rayleigh quotient iteration for maximal eigenvalue.
 * Complexity: O(n²) per iteration, converges linearly.
 *
 * @param A        n×n matrix
 * @param max_iter Maximum iterations (suggest: 100)
 * @param tol      Convergence tolerance (suggest: 1e-10)
 * @param lambda   Output: dominant eigenvalue (real part)
 * @param v        Output: corresponding eigenvector (n×1)
 * @return         0 on convergence, -1 if failed to converge
 */
int eigen_power_iteration(const Matrix *A, int max_iter, double tol,
                           double *lambda, Vector *v);

/**
 * @brief Inverse power iteration: find eigenvalue closest to shift sigma.
 * Solves (A - σI) x_{k+1} = x_k, normalizing each step.
 * Used to compute individual eigenvalues near a given shift.
 */
int eigen_inverse_iteration(const Matrix *A, double sigma, int max_iter,
                             double tol, double *lambda, Vector *v);

/**
 * @brief Rayleigh quotient iteration: cubically convergent for Hermitian matrices.
 * Combines inverse iteration with Rayleigh shift updates.
 */
int eigen_rayleigh_iteration(const Matrix *A, int max_iter, double tol,
                              double *lambda, Vector *v);

/* =========================================================================
 * L4: Gershgorin Circle Theorem
 * ========================================================================= */

/**
 * @brief Gershgorin circle theorem: Every eigenvalue of A lies in the
 * union of disks D(a_ii, R_i) where R_i = Σ_{j≠i} |a_ij|.
 *
 * This provides eigenvalue bounds without iterative computation.
 *
 * @param A        n×n matrix
 * @param centers  Output: n disk centers (a_ii)
 * @param radii    Output: n disk radii (Σ_{j≠i} |a_ij|)
 */
void eigen_gershgorin_disks(const Matrix *A, Vector *centers, Vector *radii);

/**
 * @brief Estimate spectral radius using Gershgorin bounds:
 * ρ(A) ≤ max_i (|a_ii| + Σ_{j≠i} |a_ij|) = ||A||∞
 */
double eigen_spectral_radius_bound(const Matrix *A);

/* =========================================================================
 * L1/L4: Stability Tests
 * ========================================================================= */

/**
 * @brief Test if a matrix is Hurwitz (continuous-time stable):
 * All eigenvalues have negative real parts.
 *
 * Theorem (L4, Lyapunov): A is Hurwitz iff for any Q > 0,
 * there exists P > 0 solving A^T P + P A + Q = 0.
 */
int eigen_is_hurwitz(const Matrix *A, double tol);

/**
 * @brief Test if a matrix is Schur (discrete-time stable):
 * All eigenvalues have magnitude < 1.
 */
int eigen_is_schur(const Matrix *A, double tol);

/**
 * @brief Compute the spectral abscissa: max(Re(λ)).
 * For continuous-time systems: stable iff spectral abscissa < 0.
 */
double eigen_spectral_abscissa(const Matrix *A);

/**
 * @brief Compute the spectral radius: max(|λ|).
 * For discrete-time systems: stable iff spectral radius < 1.
 */
double eigen_spectral_radius(const Matrix *A);

/**
 * @brief Find index of unstable eigenvalue with largest real part.
 * Returns -1 if all eigenvalues are stable.
 */
int eigen_find_most_unstable(const Matrix *A);

/* =========================================================================
 * L3/L5: Eigenvalue Utilities
 * ========================================================================= */

/**
 * @brief Sort eigenvalues by descending real part.
 */
void eigen_sort_by_real_part(EigenResult *er);

/**
 * @brief Sort eigenvalues by descending magnitude.
 */
void eigen_sort_by_magnitude(EigenResult *er);

/**
 * @brief Print eigenvalues to stdout.
 */
void eigen_print(const EigenResult *er, const char *label);

/**
 * @brief Count eigenvalues with negative real part.
 */
int eigen_count_stable(const EigenResult *er, double tol);

/**
 * @brief Count eigenvalues inside the unit circle.
 */
int eigen_count_schur_stable(const EigenResult *er, double tol);

/**
 * @brief Verify that eigenvalues match a given set (for pole placement).
 * Checks that for each desired pole, there's a computed eigenvalue within tol.
 * @param desired   Array of desired eigenvalue pairs (real, imag)
 * @param n_desired Number of desired eigenvalues
 * @param computed  Computed eigenvalues
 * @param tol       Matching tolerance
 * @return          1 if all match, 0 otherwise
 */
int eigen_verify_poles(const Complex *desired, int n_desired,
                        const EigenResult *computed, double tol);

/**
 * @brief Compute the eigenvector matrix V: A * V = V * diag(eigenvalues).
 * Uses inverse iteration for each eigenvalue.
 */
int eigen_compute_eigenvectors(const Matrix *A, const EigenResult *er, Matrix *V);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_EIGEN_H */
