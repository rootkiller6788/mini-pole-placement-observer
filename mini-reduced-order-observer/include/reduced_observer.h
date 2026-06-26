/**
 * @file reduced_observer.h
 * @brief Core reduced-order Luenberger observer API
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ReducedObserver create/free/init/update, state reconstruction
 *   L2: Separation principle, output injection, innovation form
 *   L3: Observer dynamics in transformed coordinates
 *   L4: Separation theorem (observer + state feedback = eigenvalue separation)
 *   L5: Continuous and discrete-time observer update algorithms
 *
 * A reduced-order observer estimates only the unmeasurable states of a
 * linear system, achieving dimension n-p instead of n for a full-order
 * observer. This reduces computational cost while maintaining exact
 * reconstruction when the system is observable.
 *
 * The observer dynamics (innovation form):
 *   dz/dt = F*z + G*u + H*y
 *   x2_hat = z + L*y
 *   x_hat = T_inv * [y; x2_hat]
 *
 * where F = A22 - L*A12, G = B2 - L*B1, H = A21 - L*A11 + F*L.
 *
 * Reference: Luenberger, D.G. (1971) "An Introduction to Observers"
 *            IEEE Trans. Automatic Control, 16(6), 596-602
 *            Friedland, B. "Advanced Control System Design" (1996)
 *            O'Reilly, J. "Observers for Linear Systems" (1983)
 */

#ifndef MINI_REDUCED_OBSERVER_H
#define MINI_REDUCED_OBSERVER_H

#include "reduced_observer_types.h"
#include "state_transform.h"
#include "observer_gain.h"
#include "error_dynamics.h"

/* =========================================================================
 * L1: Observer Lifecycle
 * ========================================================================= */

/**
 * @brief Create a reduced-order observer for the given system.
 *
 * Computes the separation transformation, extracts the state partition,
 * and allocates the observer state.
 *
 * @param sys    System description (A, B, C, D)
 * @param config Observer configuration (design method, desired poles, etc.)
 * @return Initialized ReducedObserver, or NULL on failure.
 *         Caller must free via ro_observer_free().
 */
ReducedObserver* ro_observer_create(const ROSystem *sys,
                                    const ReducedObserverConfig *config);

/**
 * @brief Free a reduced-order observer and all associated memory.
 */
void ro_observer_free(ReducedObserver *obs);

/**
 * @brief Reset the observer state to a given initial estimate.
 *
 * @param x2_hat_0  Initial estimate of unmeasured states
 */
void ro_observer_reset(ReducedObserver *obs, const RO_Vector *x2_hat_0);

/**
 * @brief Print observer configuration and current state.
 */
void ro_observer_print(const ReducedObserver *obs);

/* =========================================================================
 * L5: Continuous-Time Observer Update
 * ========================================================================= */

/**
 * @brief Update the reduced-order observer for continuous-time systems.
 *
 * Implements one Euler integration step:
 *   z_dot = F*z + G*u + H*y
 *   z(t+dt) = z(t) + dt * z_dot
 *
 * Then reconstructs:
 *   x2_hat = z + L*y
 *   x_hat = T_inv * [y; x2_hat]
 *
 * @param obs     Observer instance
 * @param u       Current input vector (m×1)
 * @param y       Current measured output (p×1)
 * @param dt      Integration time step
 * @param[out] x_hat  Full state estimate (n×1), freshly allocated
 * @return true if update succeeded
 */
bool ro_observer_update_continuous(ReducedObserver *obs,
                                   const RO_Vector *u,
                                   const RO_Vector *y,
                                   double dt,
                                   RO_Vector **x_hat);

/**
 * @brief Update using Runge-Kutta 4th order integration.
 *
 * More accurate than Euler for larger step sizes.
 */
bool ro_observer_update_rk4(ReducedObserver *obs,
                            const RO_Vector *u,
                            const RO_Vector *y,
                            double dt,
                            RO_Vector **x_hat);

/* =========================================================================
 * L5: Discrete-Time Observer Update
 * ========================================================================= */

/**
 * @brief Update the reduced-order observer for discrete-time systems.
 *
 *   z[k+1] = F_d * z[k] + G_d * u[k] + H_d * y[k]
 *   x2_hat[k+1] = z[k+1] + L_d * y[k+1]
 *   x_hat[k+1] = T_inv * [y[k+1]; x2_hat[k+1]]
 *
 * @param obs      Observer instance
 * @param u        Current input (m×1)
 * @param y_next   Next output measurement (p×1)
 * @param[out] x_hat  Full state estimate (n×1), freshly allocated
 * @return true if update succeeded
 */
bool ro_observer_update_discrete(ReducedObserver *obs,
                                 const RO_Vector *u,
                                 const RO_Vector *y_next,
                                 RO_Vector **x_hat);

/**
 * @brief Discrete-time update with prediction-correction (current output).
 *
 * Prediction step (using model):
 *   x2_pred[k+1] = F_d*x2_hat[k] + (A21_d + F_d*L_d)*y[k] + B2_d*u[k]
 *
 * Correction step (using measurement):
 *   x2_hat[k+1] = x2_pred[k+1] + L_d*(y[k+1] - A11_d*y[k] - A12_d*x2_pred[k+1] - B1_d*u[k])
 */
bool ro_observer_update_predict_correct(ReducedObserver *obs,
                                        const RO_Vector *u,
                                        const RO_Vector *y_current,
                                        const RO_Vector *y_next,
                                        RO_Vector **x_hat);

/* =========================================================================
 * L2: State Reconstruction
 * ========================================================================= */

/**
 * @brief Reconstruct the full state estimate from the current observer state.
 *
 * x_hat = T_inv * [y; z + L*y]
 *
 * @param obs     Observer instance
 * @param[out] x_hat  Full state estimate (n×1), freshly allocated
 * @return true on success
 */
bool ro_observer_get_state(const ReducedObserver *obs, RO_Vector **x_hat);

/**
 * @brief Get the estimate of unmeasured states only.
 *
 * x2_hat = z + L*y
 */
bool ro_observer_get_x2_hat(const ReducedObserver *obs, RO_Vector **x2_hat);

/**
 * @brief Get the observer internal state z.
 */
bool ro_observer_get_z(const ReducedObserver *obs, RO_Vector **z);

/**
 * @brief Compute the estimation error.
 *
 * e = x2_true - x2_hat
 */
RO_Vector* ro_observer_compute_error(const ReducedObserver *obs,
                                     const RO_Vector *x_true);

/* =========================================================================
 * L4: Separation Principle Verification
 * ========================================================================= */

/**
 * @brief Verify the separation principle: the eigenvalues of the
 * combined observer + state-feedback system are the union of the
 * controller eigenvalues and the observer eigenvalues.
 *
 * Given a controller gain K (computed assuming full state feedback),
 * the closed-loop system with observer-based feedback has eigenvalues:
 *   λ(A - B*K) ∪ λ(A22 - L*A12)
 *
 * @param A        System matrix
 * @param B        Input matrix
 * @param K        State feedback gain
 * @param A_err    Observer error dynamics matrix
 * @param tol      Tolerance for eigenvalue comparison
 * @return true if separation principle holds
 */
bool ro_verify_separation_principle(const RO_Matrix *A, const RO_Matrix *B,
                                    const RO_Matrix *K, const RO_Matrix *A_err,
                                    double tol);

/**
 * @brief Build the augmented closed-loop system with observer-based
 * state feedback and verify eigenvalue separation.
 *
 * The augmented system state is [x; e] where e = x - x_hat:
 *   d/dt [x]   [A-BK    BK    ] [x]
 *   d/dt [e] = [0      A22-L*A12] [e]
 *
 * @param A        System matrix
 * @param B        Input matrix
 * @param K        State feedback gain
 * @param A_err    Observer error dynamics (A22 - L*A12)
 * @param[out] A_aug  Augmented (2n-p)×(2n-p) closed-loop matrix
 * @return true on success
 */
bool ro_build_augmented_system(const RO_Matrix *A, const RO_Matrix *B,
                               const RO_Matrix *K, const RO_Matrix *A_err,
                               RO_Matrix **A_aug);

/* =========================================================================
 * L6: Canonical System Observers
 * ========================================================================= */

/**
 * @brief Create a reduced-order observer for a DC motor model.
 *
 * Standard 2nd-order DC motor:
 *   dx1/dt = -a11*x1 - a12*x2 + b1*u
 *   dx2/dt = -a21*x1 - a22*x2 + b2*u
 *   y = x1 (speed measurement)
 *
 * Reduced-order observer estimates x2 (armature current or torque).
 */
ReducedObserver* ro_observer_dc_motor_create(double R, double L,
                                             double Kt, double J,
                                             double b,
                                             const ReducedObserverConfig *config);

/**
 * @brief Create a reduced-order observer for an inverted pendulum.
 *
 * 4th-order model, 2 outputs (cart position, pendulum angle).
 * Reduced-order observer of order 2.
 */
ReducedObserver* ro_observer_inverted_pendulum_create(double M, double m,
                                                       double l, double g,
                                                       const ReducedObserverConfig *config);

/**
 * @brief Create a reduced-order observer for a mass-spring-damper system.
 *
 * 2nd-order model, 1 output (position).
 * Reduced-order observer of order 1 (velocity estimation).
 */
ReducedObserver* ro_observer_msd_create(double m, double c, double k,
                                         const ReducedObserverConfig *config);

/* =========================================================================
 * L7: Application-Specific Observer Creation
 * ========================================================================= */

/**
 * @brief Create a reduced-order observer for a distillation column.
 *
 * Simplified binary distillation column model (2 states, 1 output).
 * Estimates unmeasured tray composition.
 */
ReducedObserver* ro_observer_distillation_create(double alpha, double F,
                                                  double zf, double V,
                                                  const ReducedObserverConfig *config);

/**
 * @brief Create a reduced-order observer for an aircraft pitch dynamics.
 *
 * Short-period approximation: 2 states (angle of attack, pitch rate),
 * 1 output (pitch rate from gyro).
 */
ReducedObserver* ro_observer_aircraft_pitch_create(double Z_alpha, double Z_q,
                                                    double M_alpha, double M_q,
                                                    double M_delta,
                                                    const ReducedObserverConfig *config);

/**
 * @brief Create a reduced-order observer for DC-DC boost converter.
 *
 * 2 states (inductor current, capacitor voltage), 1 output (voltage).
 * Estimates inductor current from output voltage measurement.
 */
ReducedObserver* ro_observer_boost_converter_create(double L_val, double C_val,
                                                     double R_load, double Vin,
                                                     const ReducedObserverConfig *config);

/* =========================================================================
 * L5: Observer Performance Monitoring
 * ========================================================================= */

/**
 * @brief Compute the current innovation (output prediction error).
 *
 * innovation = y - C*x_hat = y_measured - y_predicted
 *
 * The innovation sequence should be zero-mean white noise if the
 * observer model matches the plant perfectly.
 */
RO_Vector* ro_observer_innovation(const ReducedObserver *obs,
                                  const RO_Vector *y_measured);

/**
 * @brief Compute the autocorrelation of the innovation sequence.
 *
 * For optimal observers, the innovation should be uncorrelated.
 * Nonzero autocorrelation indicates model mismatch or gain issues.
 */
double ro_innovation_whiteness_test(const RO_Vector **innovations,
                                    int num_samples, int lag);

/**
 * @brief Compute the observer bandwidth from the dominant pole.
 */
double ro_observer_bandwidth(const ReducedObserver *obs);

/**
 * @brief Compare observer performance: full-order vs reduced-order.
 *
 * Returns the ratio of computational operations:
 *   ops_full = O(n^2) per update
 *   ops_reduced = O((n-p)^2) per update
 */
double ro_observer_complexity_ratio(int n, int p);

#endif /* MINI_REDUCED_OBSERVER_H */
