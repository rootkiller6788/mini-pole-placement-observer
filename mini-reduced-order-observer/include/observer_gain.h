/**
 * @file observer_gain.h
 * @brief Observer gain design methods for reduced-order Luenberger observers
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ObserverGainResult, design enums (covered in types.h)
 *   L2: Pole placement for error dynamics, duality principle
 *   L3: Sylvester equation, Riccati equation for optimal gains
 *   L4: Separation principle (observer poles don't affect controllability)
 *   L5: Ackermann, Bass-Gura, LQR-based, Butterworth, ITAE methods
 *
 * The reduced-order observer gain L of dimension (n-p)×p must place the
 * eigenvalues of F = A22 - L*A12 at desired locations. Since (A22, A12) is
 * observable when (A,C) is observable, arbitrary pole placement is possible.
 *
 * By duality, observer gain design is equivalent to controller design for
 * the dual pair (A22', A12').
 *
 * Reference: Luenberger, D.G. (1971) "An Introduction to Observers"
 *            IEEE Trans. Automatic Control, 16(6), 596-602
 *            Ackermann, J. "Der Entwurf linearer Regelungssysteme" (1972)
 *            Bass & Gura (1965) "High-order design via state variables"
 *            Franklin, Powell, Emami-Naeini "Feedback Control" (8th Ed, 2019)
 */

#ifndef MINI_REDUCED_OBSERVER_GAIN_H
#define MINI_REDUCED_OBSERVER_GAIN_H

#include "reduced_observer_types.h"

/* =========================================================================
 * L5: Core Gain Design Interface
 * ========================================================================= */

/**
 * @brief Design reduced-order observer gain using specified method.
 *
 * This is the main entry point for gain design. Given the system partition
 * and desired pole locations, compute the observer gain L such that
 * eigenvalues(A22 - L*A12) = desired_poles.
 *
 * @param sys         System partition (A11, A12, A21, A22, B1, B2)
 * @param config      Observer configuration (method, poles, etc.)
 * @return ObserverGainResult (caller frees via ro_gain_result_free)
 */
ObserverGainResult* ro_design_observer_gain(const StatePartition *sys,
                                            const ReducedObserverConfig *config);

/**
 * @brief Free an ObserverGainResult.
 */
void ro_gain_result_free(ObserverGainResult *result);

/**
 * @brief Print gain design result.
 */
void ro_gain_result_print(const ObserverGainResult *result);

/* =========================================================================
 * L5: Ackermann Formula for Reduced-Order Observer
 * ========================================================================= */

/**
 * @brief Compute observer gain using Ackermann formula via duality.
 *
 * For the dual controller design problem, we compute the gain K such that
 * eigenvalues(A22' - A12'*K) = desired_poles. Then L = K'.
 *
 * The Ackermann formula gives:
 *   K = e_{n-p}' * C_cont^{-1} * α(A22')
 *
 * where C_cont is the controllability matrix, e_{n-p} is the last unit vector,
 * and α(s) = (s-λ_1)(s-λ_2)...(s-λ_{n-p}) is the desired characteristic
 * polynomial evaluated at A22'.
 *
 * @param A22    ((n-p)×(n-p)) lower-right block
 * @param A12    (p×(n-p)) upper-right block
 * @param poles  Desired pole locations (n-p of them)
 * @param n_minus_p  Number of poles = n-p
 * @return Observer gain L ((n-p)×p), caller frees
 */
RO_Matrix* ro_acker_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                         const double *poles, int n_minus_p);

/* =========================================================================
 * L5: Bass-Gura Formula for Reduced-Order Observer
 * ========================================================================= */

/**
 * @brief Compute observer gain using Bass-Gura formula.
 *
 * The Bass-Gura method:
 *   1. Transform (A22', A12') to controller companion form
 *   2. Compute the gain in companion coordinates
 *   3. Transform back to original coordinates
 *
 * This method is numerically more stable than Ackermann for high-order
 * systems.
 *
 * @param A22    Lower-right block
 * @param A12    Upper-right block
 * @param poles  Desired pole locations
 * @param n_minus_p  Number of poles
 * @return Observer gain L, caller frees
 */
RO_Matrix* ro_bass_gura_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                             const double *poles, int n_minus_p);

/* =========================================================================
 * L5: LQR-based Optimal Observer Gain
 * ========================================================================= */

/**
 * @brief Compute optimal reduced-order observer gain via Riccati equation.
 *
 * The optimal observer gain minimizes the steady-state estimation error
 * covariance. This is the deterministic analog of the Kalman filter gain
 * for the reduced-order case.
 *
 * Solves: A22*P + P*A22' - P*A12'*R^{-1}*A12*P + Q = 0
 * Then:   L = P * A12' * R^{-1}
 *
 * This is the dual of the LQR controller Riccati equation.
 *
 * @param A22      Lower-right block
 * @param A12      Upper-right block
 * @param Q        State weighting matrix ((n-p)×(n-p))
 * @param R        Output weighting matrix (p×p), positive definite
 * @param n_minus_p  Reduced dimension
 * @param p          Output dimension
 * @return Observer gain L, caller frees
 */
RO_Matrix* ro_lqr_observer_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                                const RO_Matrix *Q, const RO_Matrix *R,
                                int n_minus_p, int p);

/**
 * @brief Solve the observer Riccati equation using iterative Newton method.
 *
 * A22*P + P*A22' - P*A12'*R^{-1}*A12*P + Q = 0
 *
 * @param A22      System block
 * @param A12      Coupling block
 * @param Q        State cost (symmetric positive semi-definite)
 * @param R        Output cost (symmetric positive definite)
 * @param max_iter Maximum Newton iterations
 * @param tol      Convergence tolerance
 * @return Solution P, caller frees
 */
RO_Matrix* ro_solve_observer_riccati(const RO_Matrix *A22, const RO_Matrix *A12,
                                     const RO_Matrix *Q, const RO_Matrix *R,
                                     int max_iter, double tol);

/* =========================================================================
 * L5: Prototype Pole Patterns
 * ========================================================================= */

/**
 * @brief Generate Butterworth pole pattern of order n.
 *
 * Butterworth poles lie on a semicircle of radius ω_c in the left half-plane:
 *   s_k = ω_c * exp(j*(π/2 + π/(2n) + k*π/n)), k = 0,1,...,n-1
 *
 * This gives maximally flat magnitude response for the error dynamics.
 */
void ro_butterworth_poles(int n, double omega_c, double *real, double *imag);

/**
 * @brief Generate ITAE optimal pole pattern of order n.
 *
 * ITAE (Integral of Time-weighted Absolute Error) optimal poles minimize
 * ∫_0^∞ t|e(t)| dt for a step disturbance.
 *
 * Standard ITAE poles (normalized to ω_n=1):
 *   n=1: s = -1.0
 *   n=2: s = -0.707 ± j0.707
 *   n=3: s = -0.708, -0.521 ± j1.068
 *   n=4: s = -0.424 ± j0.263, -0.626 ± j1.074
 *   n=5: s = -0.376 ± j0.258, -0.568 ± j0.828, -0.891
 */
void ro_itae_poles(int n, double omega_n, double *real, double *imag);

/**
 * @brief Generate dominant pole pattern with specified dominant pair.
 *
 * Places one dominant complex pair and distributes remaining poles
 * at λ_dominant * factor for good separation.
 */
void ro_dominant_poles(int n, double dominant_real, double dominant_imag,
                       double separation_factor, double *real, double *imag);

/* =========================================================================
 * L4: Pole Placement Verification
 * ========================================================================= */

/**
 * @brief Verify that L indeed places the poles at desired locations.
 *
 * Computes eigenvalues of A22 - L*A12 and compares with desired poles.
 *
 * @return Maximum absolute error between desired and achieved pole locations.
 */
double ro_verify_pole_placement(const RO_Matrix *A22, const RO_Matrix *A12,
                                const RO_Matrix *L,
                                const double *desired_real,
                                const double *desired_imag, int n);

/**
 * @brief Check if the pair (A22, A12) is controllable (dual of observability).
 *
 * This is the fundamental condition for arbitrary pole placement.
 * Equivalent to the original system (A,C) being observable.
 */
bool ro_is_observer_pole_placeable(const RO_Matrix *A22, const RO_Matrix *A12);

/* =========================================================================
 * L2: Duality-Based Design
 * ========================================================================= */

/**
 * @brief Design observer gain by solving the dual state feedback problem.
 *
 * The dual system is: A_dual = A22', B_dual = A12'.
 * Controller design for (A_dual, B_dual) gives K.
 * Observer gain is L = K'.
 *
 * This method leverages all standard controller design techniques
 * for observer gain computation.
 */
RO_Matrix* ro_dual_design_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                               const double *poles, int n);

/* =========================================================================
 * L5: Discrete-Time Observer Gain
 * ========================================================================= */

/**
 * @brief Design reduced-order observer gain for discrete-time systems.
 *
 * For discrete-time systems:
 *   z[k+1] = F_d * z[k] + G_d * u[k] + H_d * y[k]
 *   x_hat[k] = T^{-1} * [y[k]; z[k] + L_d*y[k]]
 *
 * where F_d = A22_d - L_d*A12_d must have eigenvalues inside the unit circle.
 *
 * @param A22_d    Discrete-time lower-right block
 * @param A12_d    Discrete-time upper-right block
 * @param poles_z  Desired pole locations in z-plane
 * @param n        Number of poles
 * @return Observer gain L_d, caller frees
 */
RO_Matrix* ro_discrete_observer_gain(const RO_Matrix *A22_d,
                                     const RO_Matrix *A12_d,
                                     const double *poles_z, int n);

/**
 * @brief Map continuous-time pole locations to discrete-time via Tustin/bilinear.
 *
 * z = (1 + s*T/2) / (1 - s*T/2)
 */
void ro_s_to_z_poles(const double *s_real, const double *s_imag, int n,
                     double dt, double *z_real, double *z_imag);

/**
 * @brief Map discrete-time poles to continuous-time.
 *
 * s = (2/T) * (z-1)/(z+1)
 */
void ro_z_to_s_poles(const double *z_real, const double *z_imag, int n,
                     double dt, double *s_real, double *s_imag);

/* =========================================================================
 * L8: Advanced Gain Tuning
 * ========================================================================= */

/**
 * @brief Minimum-norm observer gain computation.
 *
 * Among all gains L that place poles at desired locations, find the one
 * with minimum Frobenius norm. This gives the "smallest" observer that
 * achieves the desired error dynamics.
 *
 * Formulated as: min ||L||_F subject to eig(A22 - L*A12) = Λ.
 */
RO_Matrix* ro_minimum_norm_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                                const double *poles_real,
                                const double *poles_imag, int n);

/**
 * @brief Compute observer gain with robustness to parameter uncertainty.
 *
 * Places poles in a specified region (LMI region) for guaranteed
 * robustness margins.
 */
RO_Matrix* ro_robust_gain_region(const RO_Matrix *A22, const RO_Matrix *A12,
                                 double alpha_stability, double min_damping,
                                 int n);

#endif /* MINI_REDUCED_OBSERVER_GAIN_H */
