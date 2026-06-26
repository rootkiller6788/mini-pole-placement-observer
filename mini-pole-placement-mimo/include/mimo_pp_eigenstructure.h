/**
 * @file mimo_pp_eigenstructure.h
 * @brief Eigenstructure Assignment for MIMO Pole Placement
 *
 * Beyond eigenvalue placement, eigenstructure assignment also
 * shapes the closed-loop eigenvectors to achieve desired
 * transient response characteristics (decoupling, mode shaping).
 *
 * For each desired eigenvalue lambda_i, the achievable eigenvector
 * subspace is N_i = ker([A - lambda_i*I, B]). The designer can
 * select vectors from these subspaces to meet performance goals.
 *
 * L2: Eigenstructure shaping concept
 * L3: Nullspace computation, subspace intersection
 * L4: Separation principle extension for eigenstructure
 * L5: Numerical eigenstructure assignment algorithms
 *
 * References:
 *   Andry, Shapiro, Chung, "Eigenstructure Assignment for
 *     Linear Systems" (IEEE TAES, 1983)
 *   Sobel, Lallman, "Eigenstructure Assignment for the Control
 *     of Highly Augmented Aircraft" (J. Guidance, 1989)
 *
 * Course: MIT 6.245, Stanford ENGR207B, Caltech CDS 212
 */

#ifndef MIMO_PP_EIGENSTRUCTURE_H
#define MIMO_PP_EIGENSTRUCTURE_H

#include "mimo_pp_types.h"

/* === L2/L3: Achievable eigenvector subspaces =================== */

/**
 * Compute the achievable eigenvector subspace for eigenvalue lambda.
 *
 * The closed-loop eigenvector v must satisfy:
 *   (A - BK) v = lambda v
 *   => (A - lambda*I) v + B w = 0  where w = -K v
 *   => [A - lambda*I, B] [v; w] = 0
 *
 * So [v; w] must lie in the nullspace of [A-lambda*I, B].
 * The achievable v subspace is the projection of this nullspace
 * onto the first n coordinates.
 *
 * Returns: basis vectors for achievable subspace (n × dim_subspace)
 */
int mimo_achievable_subspace(const MimoSystem *sys,
                              double lambda_re, double lambda_im,
                              Matrix *basis, int *dim_subspace);

/**
 * Compute nullspace of a real matrix via SVD.
 * Returns orthonormal basis vectors for ker(A).
 */
int matrix_nullspace(const Matrix *A, Matrix *nullspace, int *nullity, double tol);

/* === L5: Eigenstructure assignment ============================= */

/**
 * Assign complete eigenstructure (eigenvalues + eigenvectors).
 *
 * For each specified eigenvalue with eigenvector requirements,
 * finds the achievable eigenvector that best matches the desired
 * eigenvector shape (weighted least-squares projection).
 *
 * The quality of eigenvector matching is bounded by the dimension
 * of the achievable subspace: dim(N_i) = m (for m-input systems).
 * Larger m provides more degrees of freedom for shaping.
 */
int mimo_eigenstructure_assign(const MimoSystem *sys,
                                const EigenstructureSpec *specs,
                                int n_specs,
                                StateFeedbackGain *gain);

/**
 * Compute the feedback gain K from assigned eigenvectors V and
 * eigenvalues Lambda.
 *
 * Given V (n×n, columns = right eigenvectors) and Lambda
 * (diagonal of eigenvalues), K must satisfy:
 *   (A - BK) V = V Lambda
 *   => B K V = A V - V Lambda
 *
 * For square invertible V: K = Z V^{-1} where BZ = AV - V Lambda.
 * In general, solve min ||K V - Z||_F.
 */
int mimo_gain_from_eigenvectors(const MimoSystem *sys,
                                 const double *V, const double *Lambda,
                                 double *K);

/**
 * Evaluate eigenstructure assignment quality.
 * Computes:
 *   - Eigenvalue placement error
 *   - Eigenvector matching error (angle between achieved/desired)
 *   - Modal coupling matrix (off-diagonals of V^{-1}(A-BK)V)
 */
int mimo_eigenstructure_quality(const MimoSystem *sys,
                                 const StateFeedbackGain *gain,
                                 const EigenstructureSpec *specs,
                                 int n_specs,
                                 double *eig_error,
                                 double *vec_error,
                                 double *coupling);

/* === L5: Decoupling via eigenstructure ========================= */

/**
 * Design a decoupling state feedback via eigenstructure assignment.
 *
 * Achieves diagonal I/O transfer function at specified frequencies
 * by selecting eigenvectors that align with desired output directions.
 * This is an alternative to the Rosenbrock INA method using state-space.
 */
int mimo_decoupling_eigenstructure(const MimoSystem *sys,
                                    const Eigenvalues *desired_poles,
                                    const Matrix *desired_output_directions,
                                    StateFeedbackGain *gain);

/**
 * Compute the relative gain array (RGA) at DC for the closed-loop
 * system to assess channel interaction.
 *
 * RGA = G(0) .* (G(0)^{-1})^T  (element-wise multiply)
 * Values near 1 indicate good decoupling.
 */
int mimo_closed_loop_rga(const MimoSystem *sys,
                          const StateFeedbackGain *gain,
                          Matrix *rga);

/**
 * Optimize eigenvector selection to minimize off-diagonal coupling
 * in the closed-loop modal matrix.
 *
 * Minimizes: sum of squared off-diagonal entries of V^{-1}(A-BK)V
 * subject to each eigenvector being in its achievable subspace.
 */
int mimo_minimum_coupling_eigenstructure(const MimoSystem *sys,
                                          const Eigenvalues *poles,
                                          StateFeedbackGain *gain);

/**
 * Robust eigenstructure assignment: find eigenvectors that are
 * as orthogonal as possible, maximizing the condition number of
 * the eigenvector matrix while respecting achievable subspaces.
 */
int mimo_robust_eigenstructure(const MimoSystem *sys,
                                const Eigenvalues *poles,
                                StateFeedbackGain *gain);

#endif /* MIMO_PP_EIGENSTRUCTURE_H */