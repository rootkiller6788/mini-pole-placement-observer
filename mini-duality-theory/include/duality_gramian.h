#ifndef DUALITY_GRAMIAN_H
#define DUALITY_GRAMIAN_H

/**
 * @file duality_gramian.h
 * @brief Gramian Duality: Controllability ↔ Observability Gramians
 *
 * The controllability and observability Gramians are dual objects:
 *
 *   A W_c + W_c A^T + B B^T = 0   (Controllability Lyapunov eqn)
 *   A^T W_o + W_o A + C^T C = 0   (Observability Lyapunov eqn)
 *
 * Duality: W_c of (A, B) is exactly W_o of (A^T, B^T).
 *          W_o of (A, C) is exactly W_c of (A^T, C^T).
 *
 * Gramian duality is the foundation of balanced realization and
 * model reduction (Moore, 1981).
 *
 * Knowledge points:
 *   L1: Gramian definitions (finite/infinite horizon)
 *   L2: Gramian duality principle
 *   L3: Lyapunov equation as linear operator
 *   L4: Lyapunov equation solvability theorem
 *   L5: Bartels-Stewart algorithm for Lyapunov eqn
 *   L5: Balanced realization via Gramians
 *   L8: Hankel singular values and model reduction
 *
 * References:
 *   Moore (1981), "Principal Component Analysis in Linear Systems"
 *   Bartels & Stewart (1972), "Solution of the Matrix Equation AX+XB=C"
 *   Glover (1984), "All Optimal Hankel-Norm Approximations"
 */

#include "duality_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: Lyapunov Equation Definition
   ==================================================================== */

/**
 * @brief Lyapunov equation: A X + X A^T + Q = 0  (continuous-time)
 *
 * Solvability: If A is Hurwitz (all eigenvalues in open left half-plane),
 * the equation has a unique symmetric solution X.
 *
 * This is the fundamental equation for Gramian computation.
 */
typedef struct {
    double *A;           /**< System matrix, n x n                  */
    double *Q;           /**< Right-hand side, n x n (symmetric)    */
    double *X;           /**< Solution, n x n (symmetric)           */
    int     n;
    bool    solved;
    bool    is_unique;
    double  residual;    /**< ||A*X + X*A^T + Q||_F (verification)  */
    int     iterations;  /**< Iterations for iterative solvers      */
} lyapunov_eqn_t;

/* ====================================================================
   L1: Gramian Structures
   ==================================================================== */

/**
 * @brief Controllability Gramian W_c (reachability Gramian).
 *
 * W_c = ∫₀^∞ e^{At} B B^T e^{A^T t} dt
 *
 * W_c > 0 (positive definite) iff (A,B) is completely controllable.
 * trace(W_c) = total energy needed to reach states.
 */
typedef struct {
    double *W_c;              /**< Controllability Gramian, n x n  */
    double *W_c_inv;          /**< Inverse Gramian                 */
    int     n;
    int     m;
    double  trace;            /**< trace(W_c)                      */
    double  det;              /**< det(W_c)                        */
    double  eig_min;          /**< Minimum eigenvalue              */
    double  eig_max;          /**< Maximum eigenvalue              */
    double  condition;        /**< Condition number λ_max/λ_min    */
    bool    is_positive_definite;
    bool    is_finite;        /**< Requires A Hurwitz              */
} controllability_gramian_t;

/**
 * @brief Observability Gramian W_o.
 *
 * W_o = ∫₀^∞ e^{A^T t} C^T C e^{At} dt
 *
 * W_o > 0 iff (A,C) is completely observable.
 * x₀^T W_o x₀ = output energy from initial state x₀.
 */
typedef struct {
    double *W_o;              /**< Observability Gramian, n x n    */
    double *W_o_inv;          /**< Inverse Gramian                 */
    int     n;
    int     p;
    double  trace;            /**< trace(W_o)                      */
    double  det;              /**< det(W_o)                       */
    double  eig_min;          /**< Minimum eigenvalue              */
    double  eig_max;          /**< Maximum eigenvalue              */
    double  condition;        /**< Condition number                */
    bool    is_positive_definite;
    bool    is_finite;
} observability_gramian_t;

/* ====================================================================
   L2: Gramian Duality
   ==================================================================== */

/**
 * @brief Gramian duality pair.
 *
 * W_c(A, B)  =  W_o(A^T, B^T)
 * W_o(A, C)  =  W_c(A^T, C^T)
 *
 * This duality is used in balanced realization to equate
 * controllability and observability measures.
 */
typedef struct {
    controllability_gramian_t  wc_primal;   /**< W_c of primal Σ    */
    observability_gramian_t    wo_primal;   /**< W_o of primal Σ    */
    controllability_gramian_t  wc_dual;     /**< W_c of dual Σ_d    */
    observability_gramian_t    wo_dual;     /**< W_o of dual Σ_d    */

    double  wc_primal_wo_dual_diff;  /**< ||W_c(Σ) - W_o(Σ_d)||_F */
    double  wo_primal_wc_dual_diff;  /**< ||W_o(Σ) - W_c(Σ_d)||_F */
    bool    duality_verified;

    int     n;
} gramian_duality_t;

/* ====================================================================
   L5: Balanced Realization via Gramians
   ==================================================================== */

/**
 * @brief Balanced realization: coordinates where W_c = W_o = Σ (diagonal).
 *
 * In balanced coordinates, the Hankel singular values σ_i = √λ_i(W_c W_o)
 * quantify the joint controllability and observability of each state.
 *
 * States with small σ_i can be truncated for model reduction.
 */
typedef struct {
    double *T;               /**< Balancing transformation, n x n        */
    double *Tinv;            /**< Inverse transformation                 */
    double *A_bal;           /**< Balanced A = T^{-1} A T               */
    double *B_bal;           /**< Balanced B = T^{-1} B                 */
    double *C_bal;           /**< Balanced C = C T                      */
    double *hankel_sv;       /**< Hankel singular values, length n      */
    int     n, m, p;
    double  energy_decay;    /**< σ_n / σ_1 (small = good for reduction) */
    int     dominant_states; /**< #states with σ_i > ε * σ_1            */
} balanced_realization_t;

/* ====================================================================
   L5: Bartels-Stewart Algorithm Parameters
   ==================================================================== */

/**
 * @brief Bartels-Stewart algorithm for solving Lyapunov equation.
 *
 * Uses real Schur decomposition of A = U T U^T, then solves
 * the transformed equation via back-substitution.
 */
typedef struct {
    double *T_schur;         /**< Quasi-upper triangular Schur form  */
    double *U_schur;         /**< Orthogonal Schur vectors           */
    double *Q_transformed;   /**< U^T Q U (transformed RHS)         */
    double *X_solution;      /**< Solution X                         */
    int     n;
    double  residual_norm;   /**< Verification residual              */
    double  time_ms;         /**< Computation time                   */
    bool    solved;          /**< Whether solution was found          */
} bartels_stewart_t;

/* ====================================================================
   L5: Discrete-Time Gramians
   ==================================================================== */

/**
 * @brief Discrete-time Gramians.
 *
 * W_c^d = A W_c^d A^T + B B^T  (discrete Lyapunov)
 * W_o^d = A^T W_o^d A + C^T C  (discrete Lyapunov)
 *
 * Duality also holds in discrete time.
 */
typedef struct {
    double *Wc_d;            /**< Discrete controllability Gramian */
    double *Wo_d;            /**< Discrete observability Gramian   */
    int     n;
    bool    is_stable;       /**< |λ(A)| < 1 for finite Gramians   */
} discrete_gramian_t;

/* ====================================================================
   L8: Hankel Norm and Model Reduction
   ==================================================================== */

/**
 * @brief Hankel norm of the system.
 *
 * ||Σ||_H = σ_1 (maximum Hankel singular value)
 *
 * This is a fundamental system norm that quantifies the
 * "difficulty" of controlling and observing the system.
 */
typedef struct {
    double *hankel_sv;       /**< Hankel singular values, descending */
    double  hankel_norm;     /**< ||Σ||_H = σ_1                      */
    double  hsv_sum;         /**< Sum of HSV                         */
    double  hsv_ratio;       /**< σ_k / σ_1 for some k               */
    int     n;
    int     reduced_order;   /**< Suggested reduced order            */
} hankel_decomposition_t;

/* ====================================================================
   Memory Management
   ==================================================================== */

lyapunov_eqn_t            lyapunov_eqn_alloc(int n);
void                      lyapunov_eqn_free(lyapunov_eqn_t *le);
int                       lyapunov_solve_ct_gramian(const double *A, const double *Q,
                                                        int n, double *X);

controllability_gramian_t controllability_gramian_alloc(int n, int m);
void                      controllability_gramian_free(controllability_gramian_t *cg);
int                       controllability_gramian_compute(const ss_system_t *sys,
                                                          controllability_gramian_t *cg);

observability_gramian_t   observability_gramian_alloc(int n, int p);
void                      observability_gramian_free(observability_gramian_t *og);
int                       observability_gramian_compute(const ss_system_t *sys,
                                                        observability_gramian_t *og);

gramian_duality_t         gramian_duality_alloc(int n, int m, int p);
void                      gramian_duality_free(gramian_duality_t *gd);
int                       gramian_duality_verify(const ss_system_t *sys,
                                                 gramian_duality_t *gd);

balanced_realization_t    balanced_realization_alloc(int n, int m, int p);
void                      balanced_realization_free(balanced_realization_t *br);
int                      balanced_realization_compute(const ss_system_t *sys,
                                                      balanced_realization_t *br);

bartels_stewart_t         bartels_stewart_alloc(int n);
void                      bartels_stewart_free(bartels_stewart_t *bs);
int                       bartels_stewart_solve(const double *A, const double *Q,
                                                int n, bartels_stewart_t *bs);

discrete_gramian_t        discrete_gramian_alloc(int n);
void                      discrete_gramian_free(discrete_gramian_t *dg);
int                       discrete_gramian_compute(const ss_system_t *sys,
                                                   discrete_gramian_t *dg);

hankel_decomposition_t    hankel_decomposition_alloc(int n);
void                      hankel_decomposition_free(hankel_decomposition_t *hd);
int                       hankel_decomposition_compute(const controllability_gramian_t *wc,
                                                       const observability_gramian_t *wo,
                                                       hankel_decomposition_t *hd);

#ifdef __cplusplus
}
#endif
#endif /* DUALITY_GRAMIAN_H */
