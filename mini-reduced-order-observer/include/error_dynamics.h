/**
 * @file error_dynamics.h
 * @brief Error dynamics analysis for reduced-order observers
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ErrorDynamics, ObserverPerformance, ErrorState structs
 *   L2: Exponential convergence, observer error as linear system
 *   L3: Lyapunov equation for convergence rate certification
 *   L4: Lyapunov stability theorem applied to observer error
 *   L5: Numerical computation of convergence metrics
 *
 * The estimation error e(t) = x2(t) - x2_hat(t) for the reduced-order
 * observer evolves according to the autonomous linear system:
 *   de/dt = (A22 - L*A12) * e(t) = A_err * e(t)
 *
 * If A_err is Hurwitz (all eigenvalues have negative real parts), then
 * e(t) → 0 exponentially as t → ∞. The convergence rate is determined
 * by the dominant eigenvalue.
 *
 * Reference: Anderson & Moore "Optimal Filtering" (1979)
 *            Khalil, H. "Nonlinear Systems" (3rd Ed, 2002)
 *            Zhou, Doyle, Glover "Robust and Optimal Control" (1996)
 */

#ifndef MINI_REDUCED_OBSERVER_ERROR_DYNAMICS_H
#define MINI_REDUCED_OBSERVER_ERROR_DYNAMICS_H

#include "reduced_observer_types.h"

/* =========================================================================
 * L1: Error Dynamics Construction
 * ========================================================================= */

/**
 * @brief Construct the error dynamics system for a given observer gain.
 *
 * Computes:
 *   A_err = A22 - L * A12
 *   Eigenvalues of A_err
 *   Stability check, convergence rate, damping
 *   Lyapunov matrix P solving A_err'*P + P*A_err = -I
 *
 * @param A22  Lower-right block of transformed A
 * @param A12  Upper-right block
 * @param L    Observer gain matrix
 * @return ErrorDynamics (caller frees via ro_error_dynamics_free)
 */
ErrorDynamics* ro_error_dynamics_construct(const RO_Matrix *A22,
                                           const RO_Matrix *A12,
                                           const RO_Matrix *L);

/**
 * @brief Free an ErrorDynamics structure.
 */
void ro_error_dynamics_free(ErrorDynamics *ed);

/**
 * @brief Print error dynamics analysis.
 */
void ro_error_dynamics_print(const ErrorDynamics *ed);

/* =========================================================================
 * L2: Convergence Analysis
 * ========================================================================= */

/**
 * @brief Compute the exponential convergence rate α such that
 * ||e(t)|| ≤ β * ||e(0)|| * exp(-α t).
 *
 * For a Hurwitz A_err, α = -max(Re(λ(A_err))).
 */
double ro_error_convergence_rate(const RO_Matrix *A_err);

/**
 * @brief Compute the overshoot bound β such that
 * ||e(t)|| ≤ β * ||e(0)|| * exp(-α t).
 *
 * β = cond(P) where P solves the Lyapunov equation.
 */
double ro_error_overshoot_bound(const RO_Matrix *A_err);

/**
 * @brief Compute the settling time for estimation error.
 *
 * ts_5% = 3/α  (time for error to decay to 5% of initial value)
 * ts_2% = 4/α  (time for error to decay to 2% of initial value)
 *
 * @param A_err     Error dynamics matrix
 * @param[out] ts_5  5% settling time
 * @param[out] ts_2  2% settling time
 */
void ro_error_settling_time(const RO_Matrix *A_err, double *ts_5, double *ts_2);

/**
 * @brief Simulate the error dynamics forward in time.
 *
 * For continuous-time: e(t+dt) = e(t) + dt * A_err * e(t) (Euler)
 * For discrete-time:   e[k+1] = A_err_d * e[k]
 *
 * @param A_err   Error dynamics matrix
 * @param e0      Initial error vector
 * @param dt      Time step
 * @param steps   Number of time steps
 * @param[out] error_norms  Array of ||e(t)|| at each step (size steps+1, caller frees)
 * @param[out] error_traj   Array of error vectors (size steps+1, caller frees each)
 * @return Number of steps simulated
 */
int ro_error_simulate(const RO_Matrix *A_err, const RO_Vector *e0,
                      double dt, int steps,
                      double **error_norms, RO_Vector ***error_traj);

/* =========================================================================
 * L3: Lyapunov Analysis
 * ========================================================================= */

/**
 * @brief Solve the Lyapunov equation A_err' * P + P * A_err = -Q.
 *
 * If A_err is Hurwitz and Q > 0, then P > 0 is unique.
 * V(e) = e'*P*e is a Lyapunov function proving exponential stability.
 *
 * Implements the Bartels-Stewart algorithm for general matrices,
 * with a direct solution method for 2×2 and 3×3 cases.
 *
 * @param A_err  Error dynamics matrix
 * @param Q      Right-hand side matrix (typically -I)
 * @return P (caller frees), NULL if A_err not Hurwitz
 */
RO_Matrix* ro_lyapunov_solve(const RO_Matrix *A_err, const RO_Matrix *Q);

/**
 * @brief Compute the Lyapunov function value V(e) = e'*P*e.
 */
double ro_lyapunov_value(const RO_Matrix *P, const RO_Vector *e);

/**
 * @brief Verify the Lyapunov decrease condition:
 * dV/dt = -e'*Q*e < 0 for e ≠ 0.
 *
 * @return The value of dV/dt (should be negative for e ≠ 0).
 */
double ro_lyapunov_derivative(const RO_Matrix *A_err, const RO_Matrix *P,
                              const RO_Vector *e);

/**
 * @brief Compute the condition number of P as a measure of
 * how "tight" the Lyapunov function is.
 *
 * Large cond(P) means the Lyapunov function is elongated,
 * indicating possible large transient overshoot.
 */
double ro_lyapunov_condition(const RO_Matrix *A_err);

/* =========================================================================
 * L4: Stability Certification
 * ========================================================================= */

/**
 * @brief Test if error dynamics is exponentially stable (A_err is Hurwitz).
 *
 * A matrix is Hurwitz if all eigenvalues have strictly negative real parts.
 */
bool ro_is_hurwitz(const RO_Matrix *A_err);

/**
 * @brief Compute the stability margin: the distance from the dominant
 * eigenvalue to the imaginary axis.
 *
 * SM = -max(Re(λ(A_err))). Larger SM means faster convergence.
 */
double ro_stability_margin(const RO_Matrix *A_err);

/**
 * @brief Test robust stability under additive perturbation Δ.
 *
 * Checks if A_err + Δ remains Hurwitz for all ||Δ|| ≤ γ.
 *
 * By the small-gain theorem, this holds if γ < 1/||(sI - A_err)^{-1}||_∞.
 */
bool ro_robust_stability_test(const RO_Matrix *A_err, double gamma);

/* =========================================================================
 * L5: Performance Metric Computation
 * ========================================================================= */

/**
 * @brief Compute complete performance metrics from simulated error data.
 *
 * Given the time history of error norms, compute:
 *   - Steady-state error
 *   - Maximum transient error
 *   - Settling times (2%, 5%)
 *   - Overshoot percentage
 *   - Rise time
 *   - ISE, IAE, ITAE integrals
 *
 * @param error_norms  Array of error norms at each time step
 * @param times        Array of time points
 * @param num_steps    Number of time steps
 * @param dt           Time step
 * @return ObserverPerformance (caller frees)
 */
ObserverPerformance* ro_compute_performance(const double *error_norms,
                                            const double *times,
                                            int num_steps, double dt);

/**
 * @brief Free an ObserverPerformance structure.
 */
void ro_performance_free(ObserverPerformance *perf);

/**
 * @brief Print performance metrics.
 */
void ro_performance_print(const ObserverPerformance *perf);

/* =========================================================================
 * L8: Advanced Error Dynamics
 * ========================================================================= */

/**
 * @brief Analyze the effects of parameter uncertainty on error dynamics.
 *
 * Given nominal A22, A12 and perturbation bounds, compute the worst-case
 * convergence rate under structured uncertainty.
 */
double ro_worst_case_convergence(const RO_Matrix *A22_nom,
                                 const RO_Matrix *A12_nom,
                                 const RO_Matrix *L,
                                 double delta_A22, double delta_A12);

/**
 * @brief Compute the H∞ norm of the error system from disturbance to error.
 *
 * For the augmented system:
 *   de/dt = A_err * e + B_w * w
 *   z     = C_z * e
 *
 * The H∞ norm is γ_min such that ||z||_2 ≤ γ ||w||_2.
 */
double ro_error_hinf_norm(const RO_Matrix *A_err, const RO_Matrix *B_w,
                          const RO_Matrix *C_z);

#endif /* MINI_REDUCED_OBSERVER_ERROR_DYNAMICS_H */
