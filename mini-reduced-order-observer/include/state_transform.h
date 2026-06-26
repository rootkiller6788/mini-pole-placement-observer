/**
 * @file state_transform.h
 * @brief State coordinate transformations for reduced-order observer design
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: CoordinateTransform, SimilarityTransform, CanonicalForm structs
 *   L2: Separation of measured/unmeasured states via similarity transform
 *   L3: Linear transformations, basis completion, QR factorization
 *   L4: Invariance of observability/controllability under similarity
 *   L5: Observer canonical forms (observable companion, Jordan)
 *
 * To design a reduced-order observer, the system must be transformed so
 * that the output matrix C becomes [I_p  0]. This is achieved by finding
 * a nonsingular matrix T such that C*T^{-1} = [I_p  0].
 *
 * Reference: Luenberger, D.G. (1967) "Canonical Forms for Linear
 *            Multivariable Systems", IEEE Trans. AC, 12(3), 290-293
 *            Chen, C.T. "Linear System Theory and Design" (4th Ed, 2013)
 *            Kailath, T. "Linear Systems" (1980)
 */

#ifndef MINI_REDUCED_OBSERVER_STATE_TRANSFORM_H
#define MINI_REDUCED_OBSERVER_STATE_TRANSFORM_H

#include "reduced_observer_types.h"

/* =========================================================================
 * L1: Similarity Transformation
 * ========================================================================= */

/**
 * @brief Apply similarity transformation to system (A, B, C) using T.
 *
 * Computes:
 *   A_bar = T * A * T^{-1}
 *   B_bar = T * B
 *   C_bar = C * T^{-1}
 *
 * The eigenvalues, controllability, and observability are invariant
 * under similarity transformation (L4: Fundamental invariance property).
 *
 * @param A    Original system matrix (n×n)
 * @param B    Original input matrix (n×m)
 * @param C    Original output matrix (p×n)
 * @param T    Transformation matrix (n×n, must be invertible)
 * @param[out] A_bar  Transformed A (caller frees)
 * @param[out] B_bar  Transformed B (caller frees)
 * @param[out] C_bar  Transformed C (caller frees)
 * @return true on success, false if T is singular
 */
bool ro_similarity_transform(const RO_Matrix *A, const RO_Matrix *B,
                             const RO_Matrix *C, const RO_Matrix *T,
                             RO_Matrix **A_bar, RO_Matrix **B_bar,
                             RO_Matrix **C_bar);

/**
 * @brief Verify that a transformation matrix is invertible
 * (determinant not near zero).
 */
bool ro_is_invertible(const RO_Matrix *T, double tol);

/* =========================================================================
 * L2: Separation Transformation (C → [I_p  0])
 * ========================================================================= */

/**
 * @brief Find transformation T such that C * T^{-1} = [I_p  0].
 *
 * Algorithm:
 *   1. Check that C has full row rank p
 *   2. Find p linearly independent rows of C (e.g., via QR with pivoting)
 *   3. Build T^{-1} = [C^+  N] where C^+ is a right-inverse of C
 *      and N is a basis for the nullspace of C
 *   4. Set T = (T^{-1})^{-1}
 *
 * This is the fundamental transformation needed for reduced-order
 * observer design (Luenberger, 1971).
 *
 * @param C   Output matrix (p×n), must have full row rank
 * @param n   State dimension
 * @param p   Output dimension
 * @return CoordinateTransform (caller must free via ro_coordinate_transform_free)
 */
CoordinateTransform* ro_find_separation_transform(const RO_Matrix *C, int n, int p);

/**
 * @brief Build the separation transformation using QR decomposition.
 *
 * Let C = U*[R  0]*Q' (QR factorization). Then T = Q makes C*T^{-1} = [R  0].
 * Normalizing by R^{-1} gives the standard form [I_p  0].
 */
CoordinateTransform* ro_find_separation_transform_qr(const RO_Matrix *C, int n, int p);

/**
 * @brief Build the separation transformation by completing the row basis.
 *
 * Find basis vectors for nullspace of C and complete with C's row space
 * to form T^{-1}.
 */
CoordinateTransform* ro_find_separation_transform_basis(const RO_Matrix *C, int n, int p);

/**
 * @brief Free a CoordinateTransform structure.
 */
void ro_coordinate_transform_free(CoordinateTransform *ct);

/* =========================================================================
 * L3: Partition Extraction
 * ========================================================================= */

/**
 * @brief Extract the state partition from a transformed system.
 *
 * Given A_bar (n×n), B_bar (n×m), and p, partition into:
 *   A11 = A_bar[0:p, 0:p]     (p×p)
 *   A12 = A_bar[0:p, p:n]     (p×(n-p))
 *   A21 = A_bar[p:n, 0:p]     ((n-p)×p)
 *   A22 = A_bar[p:n, p:n]     ((n-p)×(n-p))
 *   B1  = B_bar[0:p, :]       (p×m)
 *   B2  = B_bar[p:n, :]       ((n-p)×m)
 *
 * @param A_bar  Transformed system matrix
 * @param B_bar  Transformed input matrix
 * @param n      Full state dimension
 * @param p      Number of outputs (measured states)
 * @param m      Number of inputs
 * @return StatePartition (caller must free via ro_state_partition_free)
 */
StatePartition* ro_extract_state_partition(const RO_Matrix *A_bar,
                                           const RO_Matrix *B_bar,
                                           int n, int p, int m);

/**
 * @brief Free a StatePartition structure.
 */
void ro_state_partition_free(StatePartition *sp);

/**
 * @brief Print a state partition with labels.
 */
void ro_state_partition_print(const StatePartition *sp);

/* =========================================================================
 * L4: Invariance Verification
 * ========================================================================= */

/**
 * @brief Verify that eigenvalues are preserved under similarity transform.
 *
 * Returns the maximum absolute difference between eigenvalues of A and A_bar.
 * Should be < tol for a correct similarity transformation.
 */
double ro_verify_eigenvalue_invariance(const RO_Matrix *A, const RO_Matrix *A_bar,
                                       double tol);

/**
 * @brief Verify that observability is preserved under similarity transform.
 *
 * Returns true if rank(observability_matrix(A,C)) == rank(observability_matrix(A_bar,C_bar)).
 */
bool ro_verify_observability_invariance(const RO_Matrix *A, const RO_Matrix *C,
                                        const RO_Matrix *A_bar, const RO_Matrix *C_bar);

/* =========================================================================
 * L5: Observer Canonical Forms
 * ========================================================================= */

/**
 * @brief Transform (A22, A12) to observer companion form.
 *
 * The observer companion form is the dual of the controller companion form:
 *   A22_obs = P * A22 * P^{-1}
 *   A12_obs = A12 * P^{-1}
 *
 * where P is constructed from the observability matrix of (A22, A12).
 *
 * @param A22  Lower-right block of transformed A
 * @param A12  Upper-right block of transformed A
 * @param[out] A22_obs  Observer companion form of A22
 * @param[out] A12_obs  Corresponding A12 in new coordinates
 * @param[out] P        Transformation matrix (caller frees)
 * @return true on success
 */
bool ro_to_observer_companion_form(const RO_Matrix *A22, const RO_Matrix *A12,
                                   RO_Matrix **A22_obs, RO_Matrix **A12_obs,
                                   RO_Matrix **P);

/**
 * @brief Transform multi-output system to block-observable form.
 *
 * For systems with p > 1, compute the observability indices and
 * construct the block-observable companion form (Luenberger canonical form).
 *
 * @param A    System matrix
 * @param C    Output matrix
 * @param[out] A_obs  Block-observable form of A
 * @param[out] C_obs  Corresponding C = [I_p  0]
 * @param[out] T      Transformation matrix
 * @return true on success
 */
bool ro_to_block_observable_form(const RO_Matrix *A, const RO_Matrix *C,
                                 RO_Matrix **A_obs, RO_Matrix **C_obs,
                                 RO_Matrix **T);

/**
 * @brief Reconstruct full state estimate from measured outputs and
 * estimated unmeasured states using the inverse transformation.
 *
 *   x_hat = T^{-1} * [y; x2_hat]
 *
 * @param T_inv    Inverse transformation matrix (n×n)
 * @param y        Measured outputs (p×1)
 * @param x2_hat   Estimated unmeasured states ((n-p)×1)
 * @param x_hat    Full state estimate (n×1), caller frees
 * @return true on success
 */
bool ro_reconstruct_full_state(const RO_Matrix *T_inv,
                               const RO_Vector *y,
                               const RO_Vector *x2_hat,
                               RO_Vector **x_hat);

#endif /* MINI_REDUCED_OBSERVER_STATE_TRANSFORM_H */
