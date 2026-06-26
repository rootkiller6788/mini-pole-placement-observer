/**
 * @file mimo_pp_lyapunov.h
 * @brief Lyapunov Equation Methods for MIMO Pole Placement
 *
 * Uses Lyapunov and Sylvester equations for pole placement,
 * stability analysis, and robustness verification.
 *
 * L3: Lyapunov equation structure, Kronecker product solution
 * L4: Lyapunov stability theorem (continuous + discrete)
 * L5: Bartels-Stewart algorithm, LMI formulations
 *
 * Key theorem: For stable A, the Lyapunov equation
 *   A X + X A^T + Q = 0
 * has unique solution X >= 0 when Q >= 0.
 * V(x) = x^T X^{-1} x is a Lyapunov function for ẋ = Ax.
 *
 * Course: MIT 6.241, Stanford ENGR209A, Caltech CDS 240,
 *         Cambridge 4F2, ETH 151-0555
 */

#ifndef MIMO_PP_LYAPUNOV_H
#define MIMO_PP_LYAPUNOV_H

#include "mimo_pp_types.h"

/* === L4/L5: Lyapunov equation solvers ========================== */

/**
 * Solve continuous-time Lyapunov equation: A X + X A^T + Q = 0
 *
 * Uses the Bartels-Stewart algorithm:
 *   1. Reduce A to real Schur form: A = U T U^T
 *   2. Transform Q: Q_tilde = U^T Q U
 *   3. Solve T Y + Y T^T + Q_tilde = 0 (back-substitution)
 *   4. Recover X: X = U Y U^T
 *
 * Complexity: O(n³)
 *
 * @param A  System matrix (n×n, stable)
 * @param Q  Symmetric RHS matrix (n×n, usually >= 0)
 * @param n  System order
 * @param X  Output solution (n×n, caller allocates)
 * @return   MIMO_PP_SUCCESS or error code
 */
int lyapunov_solve_ct(const double *A, const double *Q, int n, double *X);

/**
 * Solve discrete-time Lyapunov equation: A X A^T - X + Q = 0
 *
 * Uses the same Bartels-Stewart framework adapted for discrete time.
 * Requires |lambda_i(A)| < 1 for unique solution.
 */
int lyapunov_solve_dt(const double *A, const double *Q, int n, double *X);

/**
 * Solve Sylvester equation: A X + X B = C
 *
 * Uses the Bartels-Stewart algorithm generalized for Sylvester:
 *   1. Reduce A to real Schur form, B to real Schur form
 *   2. Transform C accordingly
 *   3. Solve via back-substitution (triangular-triangular)
 *   4. Transform back
 *
 * Complexity: O(n³ + m³)
 */
int sylvester_solve(const double *A, int n,
                     const double *B, int m,
                     const double *C, double *X);

/* === L4: Lyapunov stability analysis =========================== */

/**
 * Verify stability via Lyapunov equation.
 *
 * A is stable (Hurwitz) iff there exists X > 0 solving
 *   A X + X A^T + I = 0
 *
 * This is a constructive proof of stability: V(x) = x^T X^{-1} x
 * is a valid Lyapunov function with Vdot(x) = -x^T X^{-1} X^{-1} x < 0.
 */
bool mimo_lyapunov_stability_test(const double *A, int n, double tol);

/**
 * Compute the quadratic Lyapunov function for a stable system.
 * Returns X > 0 such that A X + X A^T + I = 0.
 */
int mimo_lyapunov_function(const double *A, int n, double *X);

/**
 * Compute the H2 norm of a stable system using the Lyapunov equation.
 *
 * ||H||_2^2 = trace(C X C^T) where A X + X A^T + B B^T = 0
 *
 * This is the energy of the impulse response.
 */
double mimo_h2_norm_lyapunov(const double *A, const double *B,
                              const double *C, int n, int m, int p);

/**
 * Compute the controllability Gramian via Lyapunov equation.
 *   A Wc + Wc A^T + B B^T = 0  (infinite horizon)
 */
int mimo_controllability_gramian(const double *A, const double *B,
                                  int n, int m, double *Wc);

/**
 * Compute the observability Gramian via Lyapunov equation.
 *   A^T Wo + Wo A + C^T C = 0
 */
int mimo_observability_gramian(const double *A, const double *C,
                                int n, int p, double *Wo);

/* === L5: Lyapunov-based pole placement ========================= */

/**
 * Pole placement using Lyapunov equation parametrization.
 *
 * For stable closed-loop A-BK, there exists X > 0 satisfying
 *   (A-BK) X + X (A-BK)^T + Q = 0
 *
 * This method parameterizes K in terms of X and Q, then
 * optimizes over the free parameters.
 */
int mimo_lyapunov_pole_placement(const MimoSystem *sys,
                                  const PoleSpec *poles,
                                  StateFeedbackGain *gain);

/**
 * Compute all feedback gains K that place the closed-loop poles
 * at desired locations AND minimize the H2 norm from
 * disturbance w to performance output z.
 *
 * Formulated as a convex optimization with Lyapunov variables.
 */
int mimo_h2_lyapunov_optimal(const MimoSystem *sys,
                              const PoleSpec *poles,
                              const Matrix *Bw,
                              const Matrix *Cz,
                              StateFeedbackGain *gain);

/**
 * Lyapunov-based robustness analysis: for a given gain K,
 * compute the maximum perturbation Delta_A such that
 * A + Delta_A - B K remains stable.
 */
double mimo_robustness_lyapunov(const MimoSystem *sys,
                                 const StateFeedbackGain *gain);

/**
 * Compute the decay rate (largest alpha) such that
 * A-BK + alpha*I is still stable.
 * Corresponds to the spectral abscissa: alpha = -max(Re(lambda_i)).
 */
double mimo_decay_rate(const double *Acl, int n);

/**
 * Compute the quadratic stability margin using parameter-dependent
 * Lyapunov functions.
 */
double mimo_quadratic_stability_margin(const MimoSystem *sys,
                                        const StateFeedbackGain *gain);

#endif /* MIMO_PP_LYAPUNOV_H */