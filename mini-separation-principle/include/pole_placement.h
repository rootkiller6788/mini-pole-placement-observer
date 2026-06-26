/**
 * @file pole_placement.h
 * @brief State feedback pole placement algorithms for control design
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: State feedback gain K, closed-loop dynamics A - B*K
 *   L2: Pole placement concept — arbitrary eigenvalue assignment
 *   L3: Controllability matrix, linear algebraic solution
 *   L4: Wonham's theorem: pole placement possible iff (A,B) controllable
 *   L5: Ackermann formula, Bass-Gura method, Sylvester equation method
 *   L6: SISO and MIMO pole placement canonical problems
 *
 * Reference: Kailath, Linear Systems (1980)
 *            Wonham, "On pole assignment in multi-input controllable linear
 *                      systems" (IEEE TAC, 1967)
 *            Ogata, Modern Control Engineering (5th Ed, 2010)
 *            Antsaklis & Michel, Linear Systems (2006)
 */

#ifndef MINI_SEP_PRINCIPLE_POLE_PLACEMENT_H
#define MINI_SEP_PRINCIPLE_POLE_PLACEMENT_H

#include "matrix.h"
#include "eigen.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L2: State Feedback Definition
 * ========================================================================= */

/**
 * @brief State feedback control law: u = -K*x.
 *
 * For system x' = A x + B u, applying u = -K x yields:
 *   x' = (A - B*K) x
 *
 * The closed-loop system matrix is A_cl = A - B K.
 * Pole placement: choose K so eigenvalues(A_cl) = desired set.
 */
typedef struct {
    Matrix *A;       /* n×n open-loop system matrix */
    Matrix *B;       /* n×m input matrix */
    Matrix *K;       /* m×n state feedback gain */
    Matrix *A_cl;    /* n×n closed-loop system matrix: A - B K */
    int     n;       /* state dimension */
    int     m;       /* input dimension (m=1 for SISO) */
} StateFeedback;

/** @brief Allocate and initialize state feedback structure */
StateFeedback *state_feedback_create(int n, int m);

/** @brief Free state feedback structure */
void state_feedback_free(StateFeedback *sf);

/** @brief Compute closed-loop matrix: A_cl = A - B*K */
int state_feedback_compute_closed_loop(StateFeedback *sf);

/* =========================================================================
 * L2: Controllability for Pole Placement
 * ========================================================================= */

/**
 * @brief Build controllability matrix C = [B, AB, A²B, ..., A^{n-1}B].
 *
 * L1 Definition: The controllability matrix is the fundamental object
 * for testing whether a state can be driven to any desired value.
 * System (A,B) is controllable iff rank(C) = n.
 *
 * Complexity: O(n²·m)
 */
int controllability_matrix(const Matrix *A, const Matrix *B, Matrix *C);

/**
 * @brief Test controllability of (A, B) pair via rank check.
 * @param tol  Tolerance for zero singular value detection
 * @return     1 if controllable, 0 if not, -1 on error
 */
int is_controllable(const Matrix *A, const Matrix *B, double tol);

/**
 * @brief Compute controllability staircase form via orthogonal reduction.
 * Separates controllable and uncontrollable subspaces.
 * Used to verify Wonham's theorem precondition.
 */
int controllability_staircase(const Matrix *A, const Matrix *B,
                               Matrix *A_c, Matrix *B_c, int *n_controllable);

/* =========================================================================
 * L5: Pole Placement Algorithms — SISO
 * ========================================================================= */

/**
 * @brief Ackermann's formula for SISO pole placement.
 *
 * Theorem (L4): For controllable (A,b), there exists a unique K such that
 * eigenvalues(A - b*K) = {λ₁, ..., λ_n}.
 *
 * Algorithm (L5): K = e_n^T · C^{-1} · p(A)
 * where C is the controllability matrix and p(s) = Π(s - λ_i).
 *
 * Complexity: O(n³)
 *
 * @param A     n×n system matrix
 * @param b     n×1 input vector (SISO)
 * @param poles Desired closed-loop poles (Complex array of n elements)
 * @param K     Output row vector (size n) of feedback gains
 * @return      0 on success, -1 if uncontrollable
 */
int pole_placement_ackermann(const Matrix *A, const Matrix *b,
                              const Complex *poles, Matrix *K);

/**
 * @brief Bass-Gura formula for SISO pole placement.
 *
 * Algorithm (L5): Alternative to Ackermann that transforms to
 * controllable canonical form first. Often better conditioned.
 * Steps:
 *   1. Compute characteristic polys: a(s) = det(sI - A), d(s) = Π(s - λ_i)
 *   2. Transform gains via controllability matrix
 *   3. K = (a_c - d_c) · T^{-1} where T is transformation to canonical form
 *
 * Complexity: O(n³)
 */
int pole_placement_bass_gura(const Matrix *A, const Matrix *b,
                              const Complex *poles, Matrix *K);

/**
 * @brief Pole placement via solving the Sylvester equation.
 *
 * Method (L5): For desired eigenvalues as the spectrum of Λ,
 * choose random X (such that (Λ, X^T b) is observable), solve:
 *   A X - X Λ = -b K
 * This is a numerically robust alternative for ill-conditioned problems.
 */
int pole_placement_sylvester(const Matrix *A, const Matrix *b,
                              const Complex *poles, Matrix *K);

/* =========================================================================
 * L5: Pole Placement — MIMO Extension
 * ========================================================================= */

/**
 * @brief Multi-input pole placement via dyadic reduction.
 *
 * For MIMO systems with m > 1 inputs, the gain K is not unique.
 * This algorithm constructs a rank-1 equivalent single-input problem.
 *
 * Algorithm (L5): Robust eigenstructure assignment using the
 * Moore-Penrose approach: pick b̃ = B w for random w, solve SISO.
 *
 * @param A     n×n system matrix
 * @param B     n×m input matrix
 * @param poles Desired closed-loop poles (n elements)
 * @param K     Output m×n feedback gain
 */
int pole_placement_mimo_dyadic(const Matrix *A, const Matrix *B,
                                const Complex *poles, Matrix *K);

/**
 * @brief Robust pole placement using condition number minimization.
 * Finds K that minimizes the eigenvalue condition number of A - B K,
 * improving robustness to perturbations.
 */
int pole_placement_robust(const Matrix *A, const Matrix *B,
                           const Complex *poles, Matrix *K);

/* =========================================================================
 * L5: Gain Margin and Robustness
 * ========================================================================= */

/**
 * @brief Compute the gain margin of a state feedback design.
 * Tests diagonal scaling: for what range of gains α does A - α B K remain stable?
 */
int state_feedback_gain_margin(const StateFeedback *sf, double *margin_low,
                                double *margin_high);

/**
 * @brief Verify that closed-loop poles match desired values.
 * @param sf       State feedback with computed A_cl
 * @param desired  Desired poles
 * @param tol      Matching tolerance
 * @return         Number of poles matching
 */
int verify_closed_loop_poles(const StateFeedback *sf,
                              const Complex *desired, double tol);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_POLE_PLACEMENT_H */
