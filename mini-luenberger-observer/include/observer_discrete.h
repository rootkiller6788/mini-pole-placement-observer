/**
 * @file observer_discrete.h
 * @brief Discrete-Time Luenberger Observer — Sampled-Data and Digital Implementation
 * @module mini-luenberger-observer
 *
 * In digital control systems, the observer operates on sampled measurements
 * at discrete time instants. This module provides the complete theory and
 * implementation of discrete-time Luenberger observers:
 *
 *   x̂[k+1] = A_d·x̂[k] + B_d·u[k] + L_d·(y[k] − C·x̂[k])
 *
 * Knowledge coverage:
 *   L1: Discrete observer structure, prediction-correction cycle
 *   L2: Current observer vs prediction observer, deadbeat observer
 *   L3: Z-transform analysis of estimation error, pulse transfer function
 *   L4: Schur stability, discrete Lyapunov equation,
 *        Separation principle for sampled-data systems
 *   L5: Discrete pole placement, deadbeat design, multirate observer
 *   L7: Automotive ECU state estimation, digital motor control
 *
 * References:
 *   Franklin, Powell & Workman, "Digital Control of Dynamic Systems" (1998)
 *   Ogata, "Discrete-Time Control Systems" (1995) Ch. 8
 *   Astrom & Wittenmark, "Computer-Controlled Systems" (1997) Ch. 11
 *   Middleton & Goodwin, "Digital Control and Estimation" (1990)
 */

#ifndef OBSERVER_DISCRETE_H
#define OBSERVER_DISCRETE_H

#include "luenberger_observer.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Discrete Observer Types
 * ========================================================================= */

/**
 * @brief Prediction observer vs Current observer enumeration.
 *
 * Prediction observer: uses y[k] to predict x̂[k+1]
 *   x̂[k+1] = A·x̂[k] + B·u[k] + L·(y[k] − C·x̂[k])
 *
 * Current observer: uses y[k] to correct x̂[k] first, then predict
 *   x̄[k]   = x̂[k] + L_c·(y[k] − C·x̂[k])     (measurement update)
 *   x̂[k+1] = A·x̄[k] + B·u[k]                  (time update)
 * Equivalent to prediction observer with L = A·L_c
 */
typedef enum {
    DISCRETE_PREDICTION_OBSERVER = 0,
    DISCRETE_CURRENT_OBSERVER    = 1,
    DISCRETE_DEADBEAT_OBSERVER   = 2
} DiscreteObserverType;

/**
 * @brief Discrete-time observer configuration.
 */
typedef struct {
    double  dt;                  /**< Sample time (> 0) */
    double *Ad;                  /**< Discrete system matrix (n×n) */
    double *Bd;                  /**< Discrete input matrix (n×m) */
    double *Cd;                  /**< Discrete output matrix (p×n) */
    double *Ld;                  /**< Discrete observer gain (n×p) */
    double *x_hat;               /**< Current estimate (n×1) */
    int     n;                   /**< State dimension */
    int     m;                   /**< Input dimension */
    int     p;                   /**< Output dimension */
    DiscreteObserverType type;   /**< Observer type */
    int     use_anti_windup;     /**< Enable anti-windup for saturated actuators */
    double  aw_gain;             /**< Anti-windup gain */
} DiscreteObserver;

/**
 * @brief Multirate observer — measurements arrive at slower rate than control.
 *
 * When output is sampled at period T_s > T_c (control period),
 * the observer must handle missing measurements between samples.
 * This is common in networked control systems.
 */
typedef struct {
    DiscreteObserver *fast_obs;  /**< Fast-rate observer (at control period) */
    int     fast_rate;           /**< Fast rate multiplier (T_s / T_c) */
    int     slow_count;          /**< Counter since last measurement */
    int     measurement_pending; /**< 1 = new measurement available */
    double *y_buffered;          /**< Most recent measurement (p×1) */
} MultirateObserver;

/* =========================================================================
 * L1: Lifecycle
 * ========================================================================= */

/**
 * @brief Create a discrete-time observer.
 */
DiscreteObserver* discrete_observer_create(int n, int m, int p, double dt);
void discrete_observer_free(DiscreteObserver *dobs);

/**
 * @brief Set the discrete-time system matrices.
 */
int discrete_observer_set_system(DiscreteObserver *dobs,
                                  const double *Ad, const double *Bd,
                                  const double *Cd);

/* =========================================================================
 * L2/L5: Discrete Design Algorithms
 * ========================================================================= */

/**
 * @brief Design a discrete observer gain Ld by placing error dynamics poles.
 *
 * Continuous-time poles s_i are mapped to discrete poles z_i = exp(s_i·dt).
 * The design then places eigenvalues of (Ad − Ld·Cd) at z_i.
 *
 * @param dobs       discrete observer (Ad, Cd must be set)
 * @param poles_ct_r continuous-time desired pole real parts (n)
 * @param poles_ct_i continuous-time desired pole imaginary parts (n)
 * @return 0 on success
 */
int discrete_observer_design(DiscreteObserver *dobs,
                              const double *poles_ct_r,
                              const double *poles_ct_i);

/**
 * @brief Design a deadbeat observer.
 *
 * Deadbeat observer places ALL eigenvalues of (Ad − Ld·Cd) at z = 0.
 * This guarantees that the estimation error becomes exactly zero in
 * at most n steps for an observable system.
 *
 * Theorem (Deadbeat Observer):
 *   For an observable discrete-time system, there exists Ld such that
 *   (Ad − Ld·Cd) is nilpotent (all eigenvalues zero). Then e[k] = 0
 *   for all k ≥ n, regardless of initial error.
 *
 * @param dobs  discrete observer (Ad, Cd must be set)
 * @return 0 on success
 */
int discrete_deadbeat_design(DiscreteObserver *dobs);

/**
 * @brief Design a current-type observer.
 *
 * Converts a prediction observer gain L_p to current observer gain L_c:
 *   L_c = A⁻¹·L_p   (if A is invertible)
 *
 * @param dobs  discrete observer with prediction gain Ld set
 * @return 0 on success
 */
int discrete_convert_to_current(DiscreteObserver *dobs);

/* =========================================================================
 * L2/L5: Runtime Operation
 * ========================================================================= */

/**
 * @brief Execute one step of the discrete observer.
 *
 * @param dobs  discrete observer
 * @param y     measurement at time k (p×1)
 * @param u     input at time k (m×1)
 * Complexity: O(n² + np + nm)
 */
void discrete_observer_step(DiscreteObserver *dobs, const double *y,
                             const double *u);

/**
 * @brief Execute measurement update only (current observer correction step).
 */
void discrete_observer_measurement_update(DiscreteObserver *dobs,
                                           const double *y);

/**
 * @brief Execute time update only (prediction step).
 */
void discrete_observer_time_update(DiscreteObserver *dobs, const double *u);

/**
 * @brief Get current estimate.
 */
void discrete_observer_get_estimate(const DiscreteObserver *dobs, double *x_hat);

/**
 * @brief Reset estimate.
 */
void discrete_observer_reset(DiscreteObserver *dobs, const double *x0);

/* =========================================================================
 * L3: Z-Domain Analysis
 * ========================================================================= */

/**
 * @brief Compute the observer pulse transfer function from y to x̂.
 *
 * X̂(z) = (zI − Ad + Ld·Cd)⁻¹ · Ld · Y(z)
 *       + (zI − Ad + Ld·Cd)⁻¹ · Bd · U(z)
 *
 * @param dobs    discrete observer
 * @param H_yx    output: coefficients of transfer function from y to x̂
 *                (n × p × n), row-major per output
 * @param order   output: detected order of each channel
 * @return 0 on success
 */
int discrete_observer_transfer_function(const DiscreteObserver *dobs,
                                         double *H_yx, int *order);

/**
 * @brief Compute the observer error pulse transfer function from e₀ to e[k].
 *
 * E(z) = z·(zI − Ad + Ld·Cd)⁻¹ · e₀
 *
 * @param dobs  observer
 * @param poles output: poles of error transfer function (n complex pairs)
 * @param zeros output: zeros (n values per channel)
 * @return 0 on success
 */
int discrete_observer_error_tf(const DiscreteObserver *dobs,
                                double *poles_r, double *poles_i,
                                double *zeros_r, double *zeros_i);

/* =========================================================================
 * L4: Discrete Stability Theorems
 * ========================================================================= */

/**
 * @brief Check if the discrete error dynamics is Schur stable.
 * Schur theorem: all eigenvalues of (Ad − Ld·Cd) have |λ| < 1.
 *
 * @return 1 if Schur stable, 0 otherwise
 */
int discrete_observer_is_stable(const DiscreteObserver *dobs);

/**
 * @brief Compute the spectral radius of error dynamics.
 * Convergence rate: ||e[k]|| ≈ O(ρ^k) where ρ = max|λ|.
 */
double discrete_observer_spectral_radius(const DiscreteObserver *dobs);

/**
 * @brief Discrete Lyapunov stability analysis.
 * Solves (Ad−Ld·Cd)ᵀ·P·(Ad−Ld·Cd) − P = −Q for P.
 * @param dobs  observer
 * @param P     output Lyapunov matrix (n×n), row-major
 * @return 0 if stable (P > 0 found), -1 if unstable
 */
int discrete_lyapunov_analysis(const DiscreteObserver *dobs, double *P);

/* =========================================================================
 * L5: Discretization Methods
 * ========================================================================= */

/**
 * @brief Discretize a continuous-time system for observer design.
 *
 * Methods:
 *   0 — Zero-Order Hold (ZOH): Ad = exp(A·dt), Bd = ∫exp(A·τ)dτ·B
 *   1 — Forward Euler:         Ad = I + A·dt, Bd = B·dt
 *   2 — Backward Euler:        Ad = (I − A·dt)⁻¹, Bd = (I−A·dt)⁻¹·B·dt
 *   3 — Tustin/Bilinear:       Ad = (I+A·dt/2)/(I−A·dt/2), Bd = ...
 *
 * @param A      continuous system matrix (n×n)
 * @param B      continuous input matrix (n×m)
 * @param C      output matrix (p×n) — unchanged by discretization
 * @param n,m,p  dimensions
 * @param dt     sample time
 * @param method discretization method (0-3)
 * @param Ad     output discrete A matrix (n×n)
 * @param Bd     output discrete B matrix (n×m)
 * @return 0 on success
 */
int discretize_system(const double *A, const double *B, const double *C,
                       int n, int m, int p, double dt, int method,
                       double *Ad, double *Bd);

/**
 * @brief Zero-order hold discretization using matrix exponential.
 * Most accurate method for control applications.
 */
int discretize_zoh(const double *A, const double *B, int n, int m,
                    double dt, double *Ad, double *Bd);

/**
 * @brief Tustin (bilinear) discretization.
 * Preserves stability but warps frequency axis.
 */
int discretize_tustin(const double *A, const double *B, int n, int m,
                       double dt, double *Ad, double *Bd);

/* =========================================================================
 * L5: Multirate Observer
 * ========================================================================= */

/**
 * @brief Create a multirate observer.
 * @param fast_rate  number of control steps per measurement sample
 */
MultirateObserver* multirate_observer_create(int n, int m, int p,
                                              double dt, int fast_rate);
void multirate_observer_free(MultirateObserver *mobs);

/**
 * @brief Step the multirate observer with a control update.
 * If a new measurement is available, also performs correction.
 */
void multirate_observer_step(MultirateObserver *mobs,
                              const double *y, int y_available,
                              const double *u);

/**
 * @brief Get current estimate from multirate observer.
 */
void multirate_observer_get_estimate(const MultirateObserver *mobs,
                                      double *x_hat);

/* =========================================================================
 * L5: Anti-Windup for Observers
 *
 * When the actuator saturates and the observer uses the commanded u
 * (not the actual u), the estimate diverges. Anti-windup feeds back
 * the difference between commanded and actual input.
 * ========================================================================= */

/**
 * @brief Enable anti-windup in the discrete observer.
 * @param gain  anti-windup gain (typical: 1.0 to 10.0)
 */
void discrete_observer_set_anti_windup(DiscreteObserver *dobs, double gain);

/**
 * @brief Observer step with saturation — uses actual (saturated) input.
 * @param u_cmd    commanded input
 * @param u_actual actual (saturated) input applied to plant
 */
void discrete_observer_step_saturated(DiscreteObserver *dobs,
                                       const double *y,
                                       const double *u_cmd,
                                       const double *u_actual);

/* =========================================================================
 * L5: Error Bounds for Discrete Observers
 * ========================================================================= */

/**
 * @brief Compute guaranteed error bound after k steps.
 *
 * ||e[k]|| ≤ M · ρ^k · ||e[0]||
 *
 * where ρ = spectral radius of (Ad−Ld·Cd) and M = condition number factor.
 *
 * @param dobs   observer
 * @param M      output: overshoot bound
 * @param rho    output: decay rate
 * @param steps_to_1pct  output: steps until error < 1% of initial
 */
void discrete_error_bounds(const DiscreteObserver *dobs,
                            double *M, double *rho, int *steps_to_1pct);

/**
 * @brief Compute the number of steps needed for error to drop below tolerance.
 */
int discrete_error_settling_steps(const DiscreteObserver *dobs, double tolerance);

/**
 * @brief Simulate discrete error trajectory given initial error.
 * @param e0      initial error (n×1)
 * @param n_steps number of steps to simulate
 * @param e_norms output: error norms at each step (n_steps+1 values)
 */
void discrete_error_simulate(const DiscreteObserver *dobs,
                              const double *e0, int n_steps,
                              double *e_norms);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_DISCRETE_H */
