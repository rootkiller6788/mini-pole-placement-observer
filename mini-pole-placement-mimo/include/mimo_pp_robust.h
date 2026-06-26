/**
 * @file mimo_pp_robust.h
 * @brief Robust Pole Placement for MIMO Systems
 *
 * Implements the Kautsky-Nichols-Van Dooren (KNV) algorithm and
 * related robust pole placement methods.
 *
 * The core idea: among all gains K assigning desired eigenvalues,
 * choose the one that minimizes the condition number of the
 * closed-loop eigenvector matrix, maximizing robustness against
 * perturbations in A and B.
 *
 * L4: Small-gain theorem, robustness margins
 * L5: KNV algorithm, condition number minimization
 * L8: Robust control theory
 *
 * References:
 *   Kautsky, Nichols, Van Dooren, "Robust Pole Assignment in
 *     Linear State Feedback" (Int. J. Control, 1985)
 *   Tits & Yang, "Globally Convergent Algorithms for Robust
 *     Pole Assignment by State Feedback" (IEEE TAC, 1996)
 *
 * Course: MIT 6.245, Stanford ENGR210B, Caltech CDS 212,
 *         Cambridge 4F2, ETH 151-0563
 */

#ifndef MIMO_PP_ROBUST_H
#define MIMO_PP_ROBUST_H

#include "mimo_pp_types.h"

/* === L4: Eigenvalue sensitivity analysis ======================= */

/**
 * Compute eigenvalue condition numbers for closed-loop A-BK.
 * For each eigenvalue lambda_i with left eigenvector y_i and
 * right eigenvector x_i (normalized: y_i^H x_i = 1):
 *   c_i = 1 / |y_i^H x_i|
 * Well-conditioned eigenvalues have c_i close to 1.
 */
int mimo_eigenvalue_condition(const double *Acl, int n,
                               double *cond_numbers);

/**
 * Compute the condition number of the closed-loop eigenvector
 * matrix X (where Acl X = X Lambda).
 *   kappa(X) = ||X|| * ||X^{-1}||
 * This is the key metric minimized by robust pole placement.
 */
double mimo_eigenvector_matrix_cond(const double *Acl, int n);

/**
 * Compute first-order eigenvalue sensitivity to perturbations.
 * For Acl perturbed by Delta, eigenvalue sensitivity:
 *   |Delta_lambda_i| <= c_i * ||Delta||
 * where c_i is the eigenvalue condition number.
 */
int mimo_eigenvalue_sensitivity(const double *Acl, int n,
                                 double *sensitivities);

/* === L5: KNV Robust Pole Placement ============================= */

/**
 * Initialize KNV algorithm state.
 * Selects initial orthonormal basis for each invariant subspace
 * corresponding to each desired eigenvalue.
 */
int mimo_knv_init(KnvState *state, const MimoSystem *sys,
                  const PoleSpec *poles);

/**
 * Perform one iteration of the KNV algorithm.
 * Each iteration:
 *   1. For each eigenvalue, compute QR of [A-lambda_i*I, B]^T
 *   2. Extract orthonormal basis for achievable subspace
 *   3. Update eigenvector matrix estimate
 *   4. Check convergence via eigenvector matrix condition
 */
int mimo_knv_iteration(KnvState *state, const MimoSystem *sys);

/**
 * Full KNV robust pole placement algorithm.
 * Iterates until convergence or max iterations, then computes
 * the feedback gain K from the optimized eigenvector matrix.
 *
 * Returns the final condition number of X.
 */
int mimo_knv_solve(const MimoSystem *sys, const PoleSpec *poles,
                   StateFeedbackGain *gain, KnvState *state);

/**
 * Extract the feedback gain K from eigenvector matrix X.
 * Given Acl X = X Lambda, K satisfies A - B K = X Lambda X^{-1}.
 *   K = U V^{-1} where [U; V] spans nullspace of [X^T, (X Lambda)^T]
 *
 * This function generalizes to handle the case where X may not
 * exactly diagonalize A-BK due to numerical errors.
 */
int mimo_knv_extract_gain(const MimoSystem *sys,
                           const double *X, const double *Lambda,
                           double *K);

/* === L5: Robustness analysis =================================== */

/**
 * Compute multivariable gain margin for closed-loop system.
 * The gain margin is the largest gamma such that the feedback
 * system remains stable for all perturbations K -> gamma*K.
 */
double mimo_multivariable_gain_margin(const MimoSystem *sys,
                                       const StateFeedbackGain *gain);

/**
 * Compute multivariable phase margin.
 * The phase margin is the largest phi such that the closed-loop
 * remains stable with simultaneous phase shift phi in all channels.
 */
double mimo_multivariable_phase_margin(const MimoSystem *sys,
                                        const StateFeedbackGain *gain);

/**
 * Compute H-infinity norm of the sensitivity function.
 * For state feedback, the input sensitivity is:
 *   S_i(s) = (I + K (sI-A)^{-1} B)^{-1}
 * The peak ||S_i(jw)||_inf is a key robust stability metric.
 */
double mimo_sensitivity_hinf_norm(const MimoSystem *sys,
                                   const StateFeedbackGain *gain,
                                   double w_min, double w_max, int n_pts);

/**
 * Compute the structured singular value upper bound (mu-analysis)
 * for diagonal perturbations at the plant input.
 */
double mimo_mu_upper_bound(const MimoSystem *sys,
                            const StateFeedbackGain *gain);

/**
 * Verify robust stability: check if closed-loop remains stable
 * under specified uncertainty level.
 */
bool mimo_robust_stability_check(const MimoSystem *sys,
                                  const StateFeedbackGain *gain,
                                  double uncertainty_level);

/* === L5: Alternative robust methods ============================ */

/**
 * Robust pole placement via Sylvester equation formulation.
 * Parameterizes all solutions K via the Sylvester equation
 * A X - X Lambda + B G = 0, then optimizes over G.
 */
int mimo_sylvester_robust(const MimoSystem *sys,
                           const PoleSpec *poles,
                           StateFeedbackGain *gain);

/**
 * Compute the parametric sensitivity of pole locations to
 * variations in individual entries of the A and B matrices.
 */
int mimo_parametric_sensitivity(const MimoSystem *sys,
                                 const StateFeedbackGain *gain,
                                 double *dlambda_dA,
                                 double *dlambda_dB);

/**
 * Pole placement with H2-norm minimization.
 * Finds K that assigns desired poles while minimizing the H2 norm
 * of the transfer function from disturbance to output.
 */
int mimo_h2_optimal_pole_placement(const MimoSystem *sys,
                                    const PoleSpec *poles,
                                    const Matrix *B_disturbance,
                                    const Matrix *C_performance,
                                    StateFeedbackGain *gain);

#endif /* MIMO_PP_ROBUST_H */