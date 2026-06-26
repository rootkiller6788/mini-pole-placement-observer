/**
 * @file full_order_observer.h
 * @brief Full-order Luenberger observer — core API, lifecycle, step integration
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Full-order observer struct, observer state, dynamics equation
 *   L2: Observer convergence, observer as dynamical system, estimation concept
 *   L3: Observer state-space, observer transfer function, canonical forms
 *   L5: Forward Euler, RK4 integration, observer step, observer simulation
 *   L6: Observer for canonical systems (DC motor, pendulum, flexible structures)
 *
 * Reference: Luenberger (1964, 1971), Ogata (2010), Chen (2012)
 *            Friedland, Control System Design: State-Space Methods (1986)
 */

#ifndef MINI_FOO_FULL_ORDER_OBSERVER_H
#define MINI_FOO_FULL_ORDER_OBSERVER_H

#include "observer_types.h"
#include "matrix_utils.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Full-Order Observer Lifecycle
 * ========================================================================= */

/**
 * @brief Create full-order observer of dimension n with m inputs, p outputs.
 *
 * Observer dynamics: x_hat_dot = A*x_hat + B*u + L*(y - C*x_hat)
 *
 * The observer has the SAME dimension n as the plant (hence "full-order"),
 * distinguishing it from reduced-order observers of dimension n-p.
 *
 * Allocates: A (n x n), B (n x m), C (p x n), L (n x p), A_obs (n x n).
 */
FullOrderObserver *full_observer_create(int n, int m, int p);

void full_observer_free(FullOrderObserver *obs);

/**
 * @brief Set system matrices from row-major double arrays.
 * Deep-copies data into observer's internal matrices.
 */
int full_observer_set_system(FullOrderObserver *obs,
                              const double *A_data, const double *B_data,
                              const double *C_data);

int full_observer_set_gain(FullOrderObserver *obs, const double *L_data);

/**
 * @brief Compute observer error dynamics matrix: A_obs = A - L*C.
 * Must be called after A, C, and L are set.
 */
int full_observer_compute_error_dynamics(FullOrderObserver *obs);

/* =========================================================================
 * L1: Observer State Lifecycle
 * ========================================================================= */

ObserverState *observer_state_create(int n, int p);
void observer_state_free(ObserverState *st);
void observer_state_reset(ObserverState *st);
int observer_state_set_initial(ObserverState *st, const double *x0_data);

/* =========================================================================
 * L5: Observer Step Integration Methods
 * ========================================================================= */

/**
 * @brief Compute output estimate: y_hat = C * x_hat.
 * Complexity: O(p * n).
 */
int observer_compute_output_estimate(const FullOrderObserver *obs,
                                      const ObserverState *st);

/**
 * @brief Compute innovation (residual): r = y_measured - C*x_hat.
 */
int observer_compute_residual(const FullOrderObserver *obs,
                               ObserverState *st, const Vector *y_measured);

/**
 * @brief Observer RHS (right-hand side of ODE):
 *   dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *
 * This is the core observer differential equation.
 * Complexity: O(n^2 + n*m + n*p).
 */
int observer_derivative(const FullOrderObserver *obs,
                         const Vector *x_hat, const Vector *u,
                         const Vector *y_measured, Vector *dx_hat);

/**
 * @brief Forward Euler step:
 *   x_hat(k+1) = x_hat(k) + dt * observer_derivative(...)
 *
 * Simple, first-order accurate. Suitable for fast-sampling applications.
 * Complexity: O(n^2 + n*m + n*p).
 */
int observer_step_euler(FullOrderObserver *obs, ObserverState *st,
                         const Vector *u, const Vector *y_measured, double dt);

/**
 * @brief RK4 (4th-order Runge-Kutta) step.
 *
 * Four evaluations per step, 4th-order global accuracy.
 * Recommended for most applications: better accuracy than Euler
 * at only 4x the cost.
 *
 * Complexity: O(4 * (n^2 + n*m + n*p)).
 */
int observer_step_rk4(FullOrderObserver *obs, ObserverState *st,
                       const Vector *u, const Vector *y_measured, double dt);

/* =========================================================================
 * L2: Observer Convergence and Stability
 * ========================================================================= */

int observer_is_stable(const FullOrderObserver *obs, double tol);
double observer_convergence_rate(const FullOrderObserver *obs);
double observer_time_constant(const FullOrderObserver *obs);
int observer_compute_error(const Vector *x_true, const ObserverState *st);
double observer_error_norm(const Vector *x_true, const ObserverState *st);

/* =========================================================================
 * L5: Observer Simulation
 * ========================================================================= */

int observer_simulate(FullOrderObserver *obs, ObserverState *st,
                       double t0, double tf, double dt,
                       Vector *(*u_func)(double t, void *ctx), void *u_ctx,
                       Vector *(*y_func)(double t, void *ctx), void *y_ctx,
                       Matrix *x_hat_history, Vector *t_history);

int observer_simulate_with_error(FullOrderObserver *obs, ObserverState *st,
                                  const Vector *x0_true,
                                  double t0, double tf, double dt,
                                  Vector *(*u_func)(double t, void *ctx), void *u_ctx,
                                  Matrix *x_true_history, Matrix *x_hat_history,
                                  Matrix *x_err_history, Vector *t_history);

/* =========================================================================
 * L2/L3: Observer Properties
 * ========================================================================= */

int observer_verify_poles(const FullOrderObserver *obs,
                           const Complex *desired_poles, double tol);

int observer_transfer_function_y(const FullOrderObserver *obs,
                                  double **num, double *den);

int observer_dc_gain(const FullOrderObserver *obs, Matrix *dc_gain);

int observer_is_canonical(const FullOrderObserver *obs, double tol);

void observer_print_eigenvalues(const FullOrderObserver *obs);
void observer_print(const FullOrderObserver *obs);

#ifdef __cplusplus
}
#endif

#endif /* MINI_FOO_FULL_ORDER_OBSERVER_H */
