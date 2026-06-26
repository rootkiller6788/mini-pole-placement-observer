#ifndef DUALITY_CORE_H
#define DUALITY_CORE_H

/**
 * @file duality_core.h
 * @brief Core Duality Theory Definitions and Data Structures
 *
 * The duality principle is one of the most profound structural facts in
 * linear control theory. It states that the problems of:
 *   - State feedback controller design (control)
 *   - State observer design (estimation)
 * are mathematical duals of each other under the transformation:
 *       A  →  A^T      (system matrix transpose)
 *       B  →  C^T      (input matrix ↔ output matrix transpose)
 *       C  →  B^T      (output matrix ↔ input matrix transpose)
 *
 * This duality unifies controllability/observability, LQR/Kalman filtering,
 * pole placement/observer design, and forms the foundation of the
 * Separation Principle.
 *
 * Reference: Kalman (1960), "On the General Theory of Control Systems"
 *            Wonham (1967), "On the Separation Theorem of Stochastic Control"
 *
 * Knowledge points:
 *   L1: Primal/Dual system structs (ss_system_t, duality_pair_t)
 *   L2: Duality map Φ and its properties
 *   L3: Hilbert space adjoint operator duality
 *   L4: Duality Theorem formal statements
 */

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: Core State-Space System Definition (Primal)
   ==================================================================== */

/**
 * @brief Continuous-time linear time-invariant state-space system
 *
 * Primal system Σ:  dx/dt = A x + B u
 *                    y    = C x + D u
 *
 * where x ∈ R^n (state), u ∈ R^m (input), y ∈ R^p (output).
 */
typedef struct {
    double *A;      /**< System matrix, n x n, row-major     */
    double *B;      /**< Input matrix, n x m, row-major      */
    double *C;      /**< Output matrix, p x n, row-major     */
    double *D;      /**< Feedthrough matrix, p x m, row-major */
    int n;          /**< State dimension                      */
    int m;          /**< Input dimension                      */
    int p;          /**< Output dimension                     */
    bool is_discrete; /**< false = continuous, true = discrete */
    double Ts;      /**< Sampling period (if discrete, 0 if continuous) */
} ss_system_t;

/* ====================================================================
   L1: Duality Pair — The Central Data Structure
   ==================================================================== */

/**
 * @brief Duality pair: Primal system Σ and its Dual system Σ_d
 *
 * Given primal Σ = (A, B, C, D), the dual is:
 *       Σ_d = (A^T, C^T, B^T, D^T)
 *
 * This is the Kalman duality: control of Σ ↔ estimation of Σ_d
 */
typedef struct {
    ss_system_t  primal;   /**< Original (primal) system       */
    ss_system_t  dual;     /**< Dual system Σ_d                */
    int    n;              /**< State dimension (same for both) */
    int    m;              /**< Input dim of primal = output dim of dual */
    int    p;              /**< Output dim of primal = input dim of dual */
    double condition_A;    /**< Condition number of A (quality indicator) */
    bool   is_dual_pair;   /**< True if dual is proper transpose of primal */
} duality_pair_t;

/* ====================================================================
   L1: Duality Map Φ — Formal Operator Definition
   ==================================================================== */

/**
 * @brief Duality map Φ: (A,B,C,D) → (A^T, C^T, B^T, D^T)
 *
 * Properties of Φ:
 *   - Φ is an involution: Φ(Φ(Σ)) = Σ
 *   - Φ preserves eigenvalues: σ(A) = σ(A^T)
 *   - Φ maps controllability to observability
 *   - Φ maps state feedback to output injection
 */
typedef struct {
    ss_system_t input;     /**< System before applying Φ      */
    ss_system_t output;    /**< System after applying Φ       */
    bool   is_involution;  /**< Verified Φ∘Φ = identity       */
    double spectral_error; /**< Max |λ_i(A) - λ_i(A^T)|       */
    double frob_norm_A;    /**< Frobenius norm of A           */
} duality_map_t;

/* ====================================================================
   L2: Controller-Observer Dual Pair
   ==================================================================== */

/**
 * @brief Controller-observer dual pair for pole placement duality.
 *
 * Controller: u = -K x  (state feedback)
 * Observer:   d\hat{x}/dt = A \hat{x} + B u + L (y - C \hat{x})
 *
 * The duality says: L = K^T when (A,B,C) ↔ (A^T, C^T, B^T)
 */
typedef struct {
    double *K;          /**< State feedback gain, m x n       */
    double *L;          /**< Observer gain, n x p             */
    int n, m, p;
    double *A_cl;       /**< Closed-loop A - B*K, n x n      */
    double *A_obs;      /**< Observer A - L*C, n x n          */
    double dual_error;  /**< ||L - K^T||_F (should be ~0)     */
    bool   is_dual_verified;
} controller_observer_dual_t;

/* ====================================================================
   L2: LQG Dual Pair (Separation Principle foundation)
   ==================================================================== */

/**
 * @brief LQG dual pair: LQR (deterministic optimal control)
 *        and Kalman Filter (stochastic optimal estimation).
 *
 * LQR:  min ∫(x^T Q x + u^T R u) dt  →  ARE →  K_lqr
 * Kalman:  min E[||x - x̂||²]         →  FARE → L_kalman
 *
 * Duality: (A, B, Q, R) ↔ (A^T, C^T, W, V)
 *   where Q↔W (state cost ↔ process noise covariance)
 *         R↔V (control cost ↔ measurement noise covariance)
 */
typedef struct {
    /* LQR side */
    double *Q_lqr;      /**< State cost matrix, n x n        */
    double *R_lqr;      /**< Control cost matrix, m x m      */
    double *K_lqr;      /**< Optimal LQR gain, m x n         */
    double *P_lqr;      /**< ARE solution, n x n             */

    /* Kalman side */
    double *W_kf;       /**< Process noise covariance, n x n */
    double *V_kf;       /**< Measurement noise covariance, p x p */
    double *L_kf;       /**< Kalman gain, n x p              */
    double *S_kf;       /**< FARE solution (error covariance), n x n */

    int n, m, p;
    double algebraic_duality_gap; /**< ||K_lqr^T - L_kf|| / max norms */
    bool   is_dual_verified;
} lqg_dual_pair_t;

/* ====================================================================
   L3: Inner Product and Adjoint
   ==================================================================== */

/**
 * @brief Inner product space for control systems.
 *
 * The adjoint A* of a linear operator A with respect to the standard
 * Euclidean inner product is exactly A^T (the matrix transpose).
 * This is the foundation of the duality principle.
 */
typedef struct {
    double *operator;       /**< Linear operator matrix, n x n    */
    double *adjoint;        /**< Adjoint operator, n x n          */
    int    n;
    double adjoint_error;   /**< ||A* - A^T||_F (should be 0)     */
    bool   is_self_adjoint; /**< True if A = A^T (symmetric)      */
    bool   is_skew_adjoint; /**< True if A = -A^T (skew-symmetric)*/
} adjoint_operator_t;

/* ====================================================================
   L3: Quadratic Form Duality
   ==================================================================== */

/**
 * @brief Quadratic form duality: V(x) = x^T P x
 *
 * Both LQR value function and Kalman error covariance are quadratic forms.
 * Their duality: the optimal cost-to-go matrix P (LQR) is dual to the
 * estimation error covariance S (Kalman) through the same Riccati structure.
 */
typedef struct {
    double *P;          /**< Quadratic form matrix, n x n          */
    double *gradient;   /**< Gradient ∇V = 2 P x                   */
    double *hessian;    /**< Hessian ∇²V = 2 P                     */
    int     n;
    bool    is_positive_definite;
    bool    is_symmetric;
    double  min_eigenvalue;
    double  condition_number;
} quadratic_form_t;

/* ====================================================================
   Memory Management
   ==================================================================== */

ss_system_t        ss_system_alloc(int n, int m, int p);
void               ss_system_free(ss_system_t *sys);
void               ss_system_copy(const ss_system_t *src, ss_system_t *dst);
int                ss_system_is_valid(const ss_system_t *sys);

duality_pair_t     duality_pair_alloc(int n, int m, int p);
void               duality_pair_free(duality_pair_t *dp);
int                duality_pair_build(const ss_system_t *primal,
                                      duality_pair_t *dp);

duality_map_t      duality_map_alloc(int n, int m, int p);
void               duality_map_free(duality_map_t *dm);
int                duality_map_apply(const ss_system_t *sys,
                                     duality_map_t *dm);

controller_observer_dual_t  controller_observer_dual_alloc(int n, int m, int p);
void                        controller_observer_dual_free(controller_observer_dual_t *cod);
int                         controller_observer_dual_verify(controller_observer_dual_t *cod);

lqg_dual_pair_t    lqg_dual_pair_alloc(int n, int m, int p);
void               lqg_dual_pair_free(lqg_dual_pair_t *ldp);

adjoint_operator_t adjoint_operator_alloc(int n);
void               adjoint_operator_free(adjoint_operator_t *ao);
int                adjoint_operator_verify(adjoint_operator_t *ao);

quadratic_form_t   quadratic_form_alloc(int n);
void               quadratic_form_free(quadratic_form_t *qf);
int                quadratic_form_analyze(quadratic_form_t *qf);

#ifdef __cplusplus
}
#endif
#endif /* DUALITY_CORE_H */
