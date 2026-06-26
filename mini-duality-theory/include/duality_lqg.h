#ifndef DUALITY_LQG_H
#define DUALITY_LQG_H

/**
 * @file duality_lqg.h
 * @brief LQG Duality: LQR (Optimal Control) ↔ Kalman Filter (Optimal Estimation)
 *
 * The LQG duality is one of the most profound results in control theory.
 * It states that the problem of designing an optimal linear quadratic
 * regulator is the mathematical dual of designing a Kalman filter:
 *
 *   LQR:     min ∫ (x^T Q x + u^T R u) dt   (deterministic)
 *   Kalman:  min E[||x - x̂||²]               (stochastic)
 *
 * Under the duality map Φ: (A,B,Q,R) → (A^T, C^T, W, V),
 * the LQR Riccati equation becomes the Kalman filtering Riccati equation.
 *
 * Knowledge points:
 *   L1: LQR cost structure, Kalman filter structure
 *   L2: Certainty equivalence principle
 *   L3: Algebraic Riccati Equation (ARE) structure
 *   L4: Separation principle (LQG = LQR + Kalman + duality)
 *   L5: Solving ARE via Hamiltonian/Schur method
 *   L8: LQG loop transfer recovery (LTR)
 *
 * References:
 *   Kalman (1960), "A New Approach to Linear Filtering and Prediction"
 *   Doyle & Stein (1979), "Robustness with Observers"
 *   Kwakernaak & Sivan (1972), "Linear Optimal Control Systems"
 */

#include "duality_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: LQR Problem Definition
   ==================================================================== */

/**
 * @brief Linear Quadratic Regulator (LQR) problem.
 *
 * Minimize: J = ∫₀^∞ (x^T Q x + u^T R u) dt
 * Subject to: dx/dt = A x + B u
 *
 * Solution: u = -K x, K = R^{-1} B^T P
 * where P solves the ARE: A^T P + P A - P B R^{-1} B^T P + Q = 0
 */
typedef struct {
    double *A;           /**< System matrix, n x n                */
    double *B;           /**< Input matrix, n x m                 */
    double *Q;           /**< State cost matrix, n x n (≥0)       */
    double *R;           /**< Control cost matrix, m x m (>0)     */
    double *N;           /**< Cross-term matrix, n x m (opt, =0)  */
    int     n, m;
    bool    has_cross_term;
} lqr_problem_t;

/**
 * @brief LQR solution.
 */
typedef struct {
    double *K_lqr;       /**< Optimal feedback gain, m x n        */
    double *P;           /**< ARE solution (value matrix), n x n  */
    double *A_cl;        /**< Closed-loop A - B*K, n x n          */
    double  J_opt;       /**< Optimal cost (if x₀ known)          */
    double *eig_cl_real; /**< Closed-loop poles (real parts)      */
    double *eig_cl_imag; /**< Closed-loop poles (imag parts)      */
    int     n, m;
    bool    solved;
    double  are_residual; /**< ||A^T P + P A - P B R^{-1} B^T P + Q|| */
    double  gain_margin;  /**< LQR guaranteed gain margin (≥ 6dB)  */
    double  phase_margin; /**< LQR guaranteed phase margin (≥ 60°) */
} lqr_solution_t;

/* ====================================================================
   L1: Kalman Filter Problem Definition
   ==================================================================== */

/**
 * @brief Kalman filter (steady-state) problem definition.
 *
 * System: dx/dt = A x + B u + w    (w ~ N(0,W) process noise)
 *         y     = C x + v          (v ~ N(0,V) measurement noise)
 *
 * Filter: d\hat{x}/dt = A \hat{x} + B u + L (y - C \hat{x})
 *         L = S C^T V^{-1}
 * where S solves FARE: A S + S A^T - S C^T V^{-1} C S + W = 0
 */
typedef struct {
    double *A;           /**< System matrix, n x n                */
    double *C;           /**< Output matrix, p x n                */
    double *W;           /**< Process noise covariance, n x n (≥0)*/
    double *V;           /**< Measurement noise covariance, p x p (>0) */
    int     n, p;
} kalman_filter_problem_t;

/**
 * @brief Kalman filter (steady-state) solution.
 */
typedef struct {
    double *L_kf;        /**< Kalman gain, n x p                  */
    double *S;           /**< Error covariance (FARE solution), n x n */
    double *A_obs;       /**< Observer A - L*C, n x n             */
    double *eig_obs_real;/**< Observer poles (real)               */
    double *eig_obs_imag;/**< Observer poles (imag)               */
    int     n, p;
    bool    solved;
    double  are_residual; /**< ||A S + S A^T - S C^T V^{-1} C S + W|| */
    double  trace_S;      /**< trace(S) = steady-state MSE          */
} kalman_filter_solution_t;

/* ====================================================================
   L2: LQG Duality — The Central Data Structure
   ==================================================================== */

/**
 * @brief LQG duality pair.
 *
 * When Q ↔ W and R ↔ V under the duality map, the LQR solution
 * P equals the Kalman filter solution S of the dual problem.
 *
 * Formally: P_lqr(A,B,Q,R) = S_kf(A^T, C^T, W, V) when Q=W, R=V.
 */
typedef struct {
    lqr_problem_t          lqr_primal;   /**< LQR on primal Σ    */
    lqr_solution_t         lqr_sol;      /**< LQR solution        */
    kalman_filter_problem_t kf_dual;     /**< Kalman on dual Σ_d  */
    kalman_filter_solution_t kf_sol;     /**< Kalman solution     */

    double  P_vs_S_error;    /**< ||P_lqr - S_kf||_F              */
    double  K_vs_Lt_error;   /**< ||K_lqr - L_kf^T||_F            */
    bool    duality_holds;   /**< Verified ARE ⇔ FARE equivalence */

    int     n, m, p;
} lqg_duality_t;

/* ====================================================================
   L3: Algebraic Riccati Equation (ARE)
   ==================================================================== */

/**
 * @brief Generic Algebraic Riccati Equation.
 *
 * Control ARE: A^T P + P A - P B R^{-1} B^T P + Q = 0  (min)
 * Filter ARE:  A S + S A^T - S C^T V^{-1} C S + W = 0  (min)
 *
 * Both are special cases of the general ARE:
 *   F^T X + X F - X G X + H = 0
 */
typedef struct {
    double *F;           /**< System matrix (A for CARE, A^T for FARE) */
    double *G;           /**< Quadratic term matrix, symmetric ≥0      */
    double *H;           /**< Constant term matrix, symmetric ≥0       */
    double *X;           /**< Solution (stabilizing)                   */
    int     n;
    bool    solved;
    bool    is_stabilizing;  /**< F - G X is Hurwitz                  */
    double  residual;    /**< ||F^T X + X F - X G X + H||              */
    int     iterations;  /**< Newton iterations to converge            */
} algebraic_riccati_eqn_t;

/* ====================================================================
   L4: Separation Principle
   ==================================================================== */

/**
 * @brief LQG Separation Principle result.
 *
 * Theorem: The optimal LQG controller is the combination of
 *   - A Kalman filter (estimates state from noisy measurements)
 *   - An LQR controller (computes optimal control from state estimate)
 * designed independently and then combined.
 *
 * This is possible ONLY because of duality (the estimation and control
 * Riccati equations decouple).
 */
typedef struct {
    lqr_solution_t         controller;    /**< LQR gains            */
    kalman_filter_solution_t estimator;   /**< Kalman filter gains  */
    double  *A_lqg;        /**< Augmented 2n x 2n LQG dynamics     */
    double  *eig_lqg_real; /**< LQG closed-loop eigenvalues (real)  */
    double  *eig_lqg_imag; /**< LQG closed-loop eigenvalues (imag)  */
    int     n, m, p;
    bool    is_stable;     /**< Closed-loop stability verified      */
    double  separation_gap; /**< ||eig(A_lqg) - (eig(A-BK) ∪ eig(A-LC))|| */
    bool    separation_holds;
} separation_principle_t;

/* ====================================================================
   L8: LQG/LTR (Loop Transfer Recovery)
   ==================================================================== */

/**
 * @brief LQG/LTR: Recover LQR robustness properties with observer.
 *
 * LQG controllers lose the guaranteed robustness margins of LQR.
 * LTR recovers them by tuning the Kalman filter to make the
 * loop transfer function approach the LQR loop transfer function.
 */
typedef struct {
    double *K_lqr;           /**< LQR gain                           */
    double *L_kf;            /**< Kalman filter gain                 */
    double *G_LQR;           /**< LQR loop TF at plant input         */
    double *G_LQG;           /**< LQG loop TF at plant input         */
    double  recovery_gap;    /**< ||G_LQR - G_LQG||_∞ gap           */
    double  recovery_factor; /**< q = ρ (process noise scaling)     */
    int     n_freq;          /**< Number of frequency points         */
    bool    recovered;       /**< Recovery gap < tolerance           */
} lqg_ltr_result_t;

/* ====================================================================
   Memory Management
   ==================================================================== */

lqr_problem_t            lqr_problem_alloc(int n, int m);
void                     lqr_problem_free(lqr_problem_t *lp);

lqr_solution_t           lqr_solution_alloc(int n, int m);
void                     lqr_solution_free(lqr_solution_t *ls);
int                      lqr_solve(const lqr_problem_t *problem,
                                   lqr_solution_t *solution);

kalman_filter_problem_t  kalman_filter_problem_alloc(int n, int p);
void                     kalman_filter_problem_free(kalman_filter_problem_t *kfp);

kalman_filter_solution_t kalman_filter_solution_alloc(int n, int p);
void                     kalman_filter_solution_free(kalman_filter_solution_t *kfs);
int                      kalman_filter_solve(const kalman_filter_problem_t *problem,
                                             kalman_filter_solution_t *solution);

lqg_duality_t            lqg_duality_alloc(int n, int m, int p);
void                     lqg_duality_free(lqg_duality_t *ld);
int                      lqg_duality_verify(const ss_system_t *sys,
                                            lqg_duality_t *ld);

algebraic_riccati_eqn_t  algebraic_riccati_eqn_alloc(int n);
void                     algebraic_riccati_eqn_free(algebraic_riccati_eqn_t *are);
int                      are_solve_newton(const double *F, const double *G,
                                          const double *H, int n,
                                          algebraic_riccati_eqn_t *are);

separation_principle_t   separation_principle_alloc(int n, int m, int p);
void                     separation_principle_free(separation_principle_t *sp);
int                      separation_principle_verify(const lqr_solution_t *lqr,
                                                     const kalman_filter_solution_t *kf,
                                                     separation_principle_t *sp);

lqg_ltr_result_t         lqg_ltr_result_alloc(int n, int m, int p, int n_freq);
void                     lqg_ltr_result_free(lqg_ltr_result_t *ltr);
int                      lqg_ltr_analysis(const lqr_solution_t *lqr,
                                          const kalman_filter_solution_t *kf,
                                          const ss_system_t *sys,
                                          double recovery_factor,
                                          lqg_ltr_result_t *ltr);

#ifdef __cplusplus
}
#endif
#endif /* DUALITY_LQG_H */
