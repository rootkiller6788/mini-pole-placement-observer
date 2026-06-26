/**
 * @file observer_gain.h
 * @brief Observer gain design algorithms for full-order observers
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Observer gain L definition, correction term structure
 *   L2: Duality principle linking observer and controller design
 *   L3: Observability as precondition for arbitrary eigenvalue assignment
 *   L4: Dual Wonham theorem statement: observable iff poles arbitrarily assignable
 *   L5: Dual Ackermann, dual Bass-Gura, charpoly matching, Sylvester method,
 *       spectral decomposition, MIMO dyadic design, robust MIMO
 *   L8: Condition number optimization for robust observer gain
 *
 * Reference: Luenberger (1964, 1971), Wonham (1979), Kailath (1980), Ogata (2010)
 *            Kautsky, Nichols & Van Dooren, "Robust pole assignment" (1985)
 */

#ifndef MINI_FOO_OBSERVER_GAIN_H
#define MINI_FOO_OBSERVER_GAIN_H

#include "observer_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2: Duality Principle (Fundamental Theorem of Observer Design)
 * ========================================================================= */

/**
 * @brief Design observer gain L via DUALITY with controller pole placement.
 *
 * DUALITY PRINCIPLE:
 *   Observer problem: Find L s.t. eig(A - L*C) = desired_poles
 *   Dual problem:     Find K s.t. eig(A^T - C^T*K) = desired_poles
 *   Solution:         L = K^T
 *
 * This is the single most important result in observer theory.
 * It means: every controller design method has a dual observer design method.
 *
 * L4 Theorem (Dual Wonham): For observable (A,C), there exists L placing
 * eigenvalues of (A-LC) at any symmetric set of n complex numbers.
 *
 * Proof: eig(A-LC) = eig((A-LC)^T) = eig(A^T - C^T*L^T).
 * Set K = L^T. Since (A,C) observable => (A^T,C^T) controllable,
 * by Wonham's theorem, exists K placing poles of (A^T-C^T*K).
 * Then L = K^T places poles of (A-LC). QED.
 *
 * Complexity: O(n^3).
 *
 * @param A     n x n system matrix
 * @param C     p x n output matrix
 * @param poles n desired observer poles (closed under conjugation)
 * @param L     Output: n x p observer gain matrix
 * @return      0 on success, -1 if (A,C) unobservable or invalid input.
 */
int observer_gain_dual_ackermann(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L);

/**
 * @brief Design observer gain via dual Bass-Gura formula.
 *
 * Alternative to Ackermann using controller canonical form of (A^T, C^T).
 * Steps: 1) Transform to canonical form 2) Place poles 3) Transform back.
 * Often better conditioned for high-order (>10) systems.
 *
 * Complexity: O(n^3).  Reference: Ogata (2010), Section 10-5.
 */
int observer_gain_dual_bass_gura(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L);

/* =========================================================================
 * L5: Direct Observer Gain Design (No Duality Required)
 * ========================================================================= */

/**
 * @brief Characteristic polynomial matching method for SISO observer.
 *
 * For p=1 (single output): C is 1 x n.  L is n x 1 column vector.
 * The closed-loop characteristic polynomial is:
 *   det(sI - A + L*C) = s^n + (a_1 + l_1*c_1 + ...)*s^{n-1} + ...
 * The coefficients are affine in l_i. Equating to desired polynomial
 * yields an n x n linear system.
 *
 * This method directly works with the observer structure without
 * explicitly forming the dual system.
 *
 * Complexity: O(n^3).  Reference: Chen (2012), Section 8.4.
 */
int observer_gain_charpoly_match(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L);

/**
 * @brief Observer gain via Sylvester equation method.
 *
 * Choose Lambda with desired eigenvalues, pick G such that (Lambda, G)
 * is observable. Solve for X:
 *   A*X - X*Lambda = L*C*X
 * Rearranged: given X, L = (A*X - X*Lambda) * inv(C*X).
 * X is chosen randomly and iteratively refined.
 *
 * Advantages: Numerically robust, no characteristic polynomial needed.
 * Complexity: O(n^3).  Reference: Bhattacharyya & de Souza (1982).
 */
int observer_gain_sylvester(const Matrix *A, const Matrix *C,
                             const Complex *poles, Matrix *L);

/**
 * @brief Observer gain via eigenstructure (spectral) assignment.
 *
 * For each desired eigenvalue lambda_i, choose eigenvector v_i of (A-LC):
 *   (A - L*C) * v_i = lambda_i * v_i
 * This gives p linear equations per eigenvalue (one per output).
 * The full system has n*p unknowns (elements of L) and n*n constraints.
 * For p>1, the extra degrees of freedom allow eigenvector shaping.
 *
 * Choosing orthonormal eigenvectors minimizes condition number and peaking.
 *
 * Complexity: O(n^3).  Reference: Andry, Shapiro & Chung (1983).
 *
 * @param eigenvectors Array of n desired eigenvectors (Vector* each n x 1)
 */
int observer_gain_spectral(const Matrix *A, const Matrix *C,
                            const Complex *poles, const Vector **eigenvectors,
                            Matrix *L);

/* =========================================================================
 * L5: MIMO Observer Gain Design (p > 1 outputs)
 * ========================================================================= */

/**
 * @brief MIMO observer gain via dyadic reduction.
 *
 * For p > 1 outputs, L has n*p elements but only n eigenvalue constraints.
 * Excess degrees of freedom are exploited via:
 *   1. Choose random direction vector w in R^p
 *   2. Define scalar output: c_w = w^T * C (1 x n)
 *   3. Design L_w for SISO system (A, c_w)
 *   4. Reconstruct: L = L_w * w^T  (rank-1, n x p)
 *
 * For full-rank L, use p independent directions and sum contributions.
 *
 * Complexity: O(n^3).  Reference: Kailath (1980), Section 4.4.
 */
int observer_gain_mimo_dyadic(const Matrix *A, const Matrix *C,
                               const Complex *poles, Matrix *L);

/**
 * @brief Robust MIMO observer gain design via condition number minimization.
 *
 * Optimizes the dyadic direction w (or more generally, the full L) to
 * minimize the condition number kappa(V) of the eigenvector matrix V
 * of (A-LC). Small kappa improves robustness to:
 *   - Parameter variations in A and C
 *   - Numerical roundoff in observer implementation
 *   - Initial condition sensitivity
 *
 * Uses iterative optimization (BFGS) over the Grassmann manifold of
 * output projection directions.
 *
 * Complexity: O(n^3 * n_iter).  Reference: Kautsky, Nichols &
 * Van Dooren, IEEE TAC (1985).
 */
int observer_gain_mimo_robust(const Matrix *A, const Matrix *C,
                               const Complex *poles, Matrix *L);

/* =========================================================================
 * L5: Gain Verification and Analysis
 * ========================================================================= */

/**
 * @brief Verify that computed L places poles correctly.
 * Computes eigenvalues of (A-LC) and checks against desired poles.
 * @return Number of matching poles (0 to n), -1 on error.
 */
int observer_gain_verify(const Matrix *A, const Matrix *C, const Matrix *L,
                          const Complex *desired_poles, double tol);

/**
 * @brief Compute condition number of the observer eigenvector matrix.
 * kappa = ||V||_2 * ||V^{-1}||_2 where V columns are eigenvectors of (A-LC).
 * Rule of thumb: kappa < 100 acceptable, > 1000 indicates fragile design.
 *
 * High kappa means small perturbations cause large eigenvalue shifts,
 * potentially destabilizing the observer.
 */
double observer_gain_condition_number(const Matrix *A, const Matrix *C,
                                       const Matrix *L);

/**
 * @brief Check if L produces a stable observer: all Re(eig(A-LC)) < 0.
 * @return 1 if stable, 0 if not, -1 on error.
 */
int observer_gain_is_stabilizing(const Matrix *A, const Matrix *C,
                                  const Matrix *L, double tol);

/* =========================================================================
 * L5: Dual System Utilities
 * ========================================================================= */

/**
 * @brief Build dual controllability matrix for (A^T, C^T).
 * C_dual = [C^T, A^T*C^T, (A^T)^2*C^T, ..., (A^T)^{n-1}*C^T]
 * Size: n x (n*p).  This is transpose of the observability matrix.
 */
int dual_controllability_matrix(const Matrix *A, const Matrix *C, Matrix *C_dual);

/**
 * @brief Test if (A^T, C^T) is controllable (equivalent to (A,C) observable).
 */
int is_dual_controllable(const Matrix *A, const Matrix *C, double tol);

#ifdef __cplusplus
}
#endif

#endif /* MINI_FOO_OBSERVER_GAIN_H */
