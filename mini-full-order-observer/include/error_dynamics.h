/**
 * @file error_dynamics.h
 * @brief Observer error dynamics — convergence, Lyapunov stability, robustness
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Estimation error e = x - x_hat; error dynamics e_dot = (A-LC)*e
 *   L2: Convergence concept (asymptotic, exponential), overshoot/peaking
 *   L3: Error state space, error transfer functions, duality of error dynamics
 *   L4: Lyapunov stability via quadratic Lyapunov functions
 *   L5: Error norm evolution, settling time, convergence rate computation
 *        Error ellipsoid propagation, steady-state error covariance
 *   L8: Robustness under model uncertainty, structured singular value analysis
 *
 * Reference: Luenberger (1971), Kailath (1980), Khalil (2002)
 *            Anderson & Moore, Optimal Filtering (1979)
 *            Zhou, Doyle & Glover, Robust and Optimal Control (1996)
 */

#ifndef MINI_FOO_ERROR_DYNAMICS_H
#define MINI_FOO_ERROR_DYNAMICS_H

#include "observer_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Error Dynamics Definition
 * ========================================================================= */

/**
 * @brief Compute the observer error dynamics matrix: A_err = A - L*C.
 *
 * The estimation error e(t) = x(t) - x_hat(t) satisfies the AUTONOMOUS ODE:
 *   e_dot(t) = (A - L*C) * e(t)
 *
 * Crucial property: Error dynamics are INDEPENDENT of input u(t).
 * This is why the separation principle works — the observer converges
 * regardless of the control action.
 *
 * Solution: e(t) = exp((A - L*C) * t) * e(0)
 *
 * @param A_obs Output n x n error dynamics matrix
 * @return 0 on success, -1 on error.
 */
int error_dynamics_matrix(const Matrix *A, const Matrix *L,
                           const Matrix *C, Matrix *A_obs);

/**
 * @brief Propagate initial error e(0) to time t via matrix exponential.
 * e(t) = exp(A_obs * t) * e(0)
 *
 * Uses Pade approximation with scaling-and-squaring for accuracy.
 * Complexity: O(n^3).
 *
 * @param e0 Initial error vector (n x 1)
 * @param t  Propagation time
 * @param e_t Output: error at time t (n x 1)
 * @return 0 on success, -1 on error.
 */
int error_propagation(const Matrix *A_obs, const Vector *e0,
                       double t, Vector *e_t);

/* =========================================================================
 * L2: Convergence Analysis
 * ========================================================================= */

/**
 * @brief Compute exponential convergence bound for estimation error.
 *
 * For stable A_obs: ||e(t)|| <= M * exp(-alpha * t) * ||e(0)||
 *
 * where:
 *   alpha = -max(Re(eig(A_obs))) > 0   (convergence rate)
 *   M >= 1                              (overshoot/peaking factor)
 *
 * For NORMAL matrices (A_obs*A_obs^T = A_obs^T*A_obs): M = 1.
 * For NON-NORMAL matrices: M can be arbitrarily large (peaking phenomenon).
 *
 * Reference: Trefethen & Embree, Spectra and Pseudospectra (2005)
 *
 * @param alpha Output: exponential convergence rate (> 0 for stable)
 * @param M     Output: overshoot bound (>= 1)
 * @return 0 on success, -1 if unstable.
 */
int error_convergence_bound(const Matrix *A_obs, double *alpha, double *M);

/**
 * @brief Compute settling time: time for ||e(t)|| to drop below tol * ||e(0)||.
 *
 * Conservative bound: t_s = -ln(tol / M) / alpha
 * For 2% criterion (tol = 0.02) with M=1: t_s = -ln(0.02)/alpha ≈ 3.91/alpha
 *
 * @param tol Tolerance fraction (e.g., 0.02 for 2% settling)
 * @return Settling time, or -1 if unstable.
 */
double error_settling_time(const Matrix *A_obs, double tol);

/**
 * @brief Compute maximum overshoot (peaking factor) of error norm.
 *
 * overshoot = max_{t >= 0} ||e(t)|| / ||e(0)||
 *
 * For normal matrices: overshoot = 1 (no peaking).
 * For non-normal matrices: overshoot > 1 (transient growth possible).
 *
 * The peaking phenomenon is critical in observer design:
 * large overshoot can saturate actuators or violate state constraints.
 *
 * @return Overshoot ratio >= 1, or -1 if unstable.
 */
double error_max_overshoot(const Matrix *A_obs);

/**
 * @brief Compute time to peak error (when maximum overshoot occurs).
 * @return Time of maximum overshoot, or -1 if unstable.
 */
double error_peak_time(const Matrix *A_obs);

/* =========================================================================
 * L4: Lyapunov Stability Analysis of Error Dynamics
 * ========================================================================= */

/**
 * @brief Compute quadratic Lyapunov function matrix P for error dynamics.
 *
 * Solve Lyapunov equation: A_obs^T * P + P * A_obs = -Q
 * where Q > 0 (typically Q = I).
 *
 * Then V(e) = e^T * P * e is a Lyapunov function:
 *   V(e) > 0 for e != 0 (positive definite)
 *   V_dot(e) = -e^T * Q * e < 0 for e != 0 (negative definite)
 *
 * L4 Theorem (Lyapunov): A_obs is Hurwitz iff for any Q > 0,
 * the Lyapunov equation has a unique solution P > 0.
 *
 * The condition number of P bounds the overshoot:
 *   M <= sqrt(cond(P)) = sqrt(lambda_max(P) / lambda_min(P))
 *
 * Complexity: O(n^3).
 *
 * @param Q Positive definite matrix (n x n), typically identity
 * @param P Output: solution of Lyapunov equation (n x n, symmetric)
 * @return 0 on success, -1 if A_obs not Hurwitz.
 */
int error_lyapunov_matrix(const Matrix *A_obs, const Matrix *Q, Matrix *P);

/**
 * @brief Evaluate Lyapunov function: V(e) = e^T * P * e.
 */
double error_lyapunov_value(const Matrix *P, const Vector *e);

/**
 * @brief Evaluate Lyapunov derivative: V_dot(e) = -e^T * Q * e.
 */
double error_lyapunov_derivative(const Matrix *Q, const Vector *e);

/**
 * @brief Test exponential stability via Lyapunov method.
 * Solves A_obs^T*P + P*A_obs = -I, checks P > 0 via Cholesky.
 * @return 1 if stable, 0 if not, -1 on error.
 */
int error_is_exponentially_stable(const Matrix *A_obs, double tol);

/* =========================================================================
 * L5: Error Ellipsoid Propagation (Deterministic Analysis)
 * ========================================================================= */

/**
 * @brief Propagate initial error ellipsoid through observer dynamics.
 *
 * If e(0) belongs to ellipsoid E_0 = {e : e^T * W0^{-1} * e <= 1},
 * then e(t) belongs to E_t = {e : e^T * W_t^{-1} * e <= 1}
 * where W_t = exp(A_obs * t) * W0 * exp(A_obs^T * t).
 *
 * @param W0 Initial shape matrix (n x n, positive definite)
 * @param t  Time
 * @param Wt Output: propagated shape matrix (n x n)
 * @return 0 on success, -1 on error.
 */
int error_ellipsoid_propagation(const Matrix *A_obs, const Matrix *W0,
                                 double t, Matrix *Wt);

/**
 * @brief Compute steady-state error covariance for noisy systems.
 *
 * For system with process noise w ~ (0, Q_w) and measurement noise v ~ (0, R_v),
 * the steady-state error covariance P satisfies the Lyapunov equation:
 *   (A - L*C)*P + P*(A - L*C)^T + Q_w + L*R_v*L^T = 0
 *
 * This is the deterministic counterpart to the Kalman filter error covariance.
 * The trace of P gives the mean squared estimation error.
 *
 * @param Q_w Process noise intensity (n x n, positive semidefinite)
 * @param R_v Measurement noise intensity (p x p, positive definite)
 * @param P   Output: steady-state error covariance (n x n)
 * @return 0 on success, -1 on error.
 */
int error_steady_state_covariance(const Matrix *A, const Matrix *C,
                                   const Matrix *L, const Matrix *Q_w,
                                   const Matrix *R_v, Matrix *P);

/* =========================================================================
 * L5: Error Norm Trajectories and System Gains
 * ========================================================================= */

/**
 * @brief Simulate error norm evolution from initial error e0.
 *
 * Uses matrix exponential at each time point for exact computation.
 *
 * @param t_span      Time vector [t0, t1, ..., tN] (N+1 points)
 * @param error_norms Output: ||e(t_i)|| for each time point (N+1 elements)
 * @return 0 on success, -1 on error.
 */
int error_norm_trajectory(const Matrix *A_obs, const Vector *e0,
                           const Vector *t_span, Vector *error_norms);

/**
 * @brief Compute L2 gain from initial error to error trajectory.
 *
 * gamma_2 = sqrt( integral_0^inf ||e(t)||^2 dt / ||e(0)||^2 )
 *
 * For stable A_obs: gamma_2^2 = e0^T * W_o * e0 / ||e0||^2
 * where W_o solves A_obs^T*W_o + W_o*A_obs + I = 0.
 *
 * This is the observability Gramian of the error system.
 * @return L2 gain >= 0, or -1 if unstable.
 */
double error_l2_gain(const Matrix *A_obs);

/**
 * @brief Compute L_infinity gain (peak-to-peak) from initial error.
 * gamma_inf = max_t ||e(t)||_inf / ||e(0)||_inf
 * @return L_inf gain >= 1, or -1 if unstable.
 */
double error_linf_gain(const Matrix *A_obs);

/* =========================================================================
 * L8: Robust Error Dynamics under Model Uncertainty
 * ========================================================================= */

/**
 * @brief Analyze error dynamics sensitivity to model uncertainty.
 *
 * Assume true plant: A_true = A_nominal + Delta_A.
 * Error dynamics become: e_dot = (A_nominal - L*C)*e + Delta_A * x_true.
 *
 * The additional term Delta_A * x_true acts as a disturbance.
 * The induced error is bounded by:
 *   ||e(t)|| <= ||e_nominal(t)|| + gamma * ||Delta_A|| * max ||x_true||
 * where gamma is the L_infinity gain of the error system.
 *
 * @param Delta_A          Model uncertainty matrix (n x n)
 * @param x_true           True state trajectory (n_steps x n, each row is a time step)
 * @param error_sensitivity Output: worst-case error amplification factor
 * @return 0 on success, -1 on error.
 */
int error_robustness_analysis(const Matrix *A_obs, const Matrix *Delta_A,
                               const Matrix *x_true, double *error_sensitivity);

/**
 * @brief Compute structured singular value (mu) bound.
 *
 * For additive uncertainty Delta in A with ||Delta|| <= delta,
 * the observer error dynamics remain stable for all
 *   delta < 1 / mu
 * where mu = ||(sI - A_obs)^{-1}||_{H_infinity}.
 *
 * This gives a guaranteed stability margin for the observer.
 *
 * @param mu Output: structured singular value bound (H_inf norm)
 * @return 0 on success, -1 on error.
 */
int error_structured_singular_value(const Matrix *A_obs, const Matrix *C,
                                     double *mu);

/**
 * @brief Compute the gain margin of the observer error dynamics.
 *
 * Tests: for what range of scalar gains k does A_obs - k*L*C remain stable?
 * Observer gain margin = [k_min, k_max] such that A - k*L*C is Hurwitz.
 *
 * This is the observer dual of state feedback gain margin.
 * Typical nominal value: k = 1.0 should be inside [k_min, k_max].
 *
 * @param k_min Output: lower gain margin
 * @param k_max Output: upper gain margin
 * @return 0 on success, -1 on error.
 */
int error_observer_gain_margin(const Matrix *A, const Matrix *C,
                                const Matrix *L, double *k_min, double *k_max);

#ifdef __cplusplus
}
#endif

#endif /* MINI_FOO_ERROR_DYNAMICS_H */
