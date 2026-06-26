/**
 * @file observer_control_advanced.h
 * @brief Advanced Observer-Based Control — LTR, integral action, robust,
 *        anti-windup, time-varying, and reduced-order structures
 * @module mini-observer-based-control
 *
 * Extends the basic observer-based controller with advanced topics that
 * address practical implementation challenges.
 *
 * Knowledge coverage:
 *   L1: Integral-augmented observer controller, anti-windup struct
 *   L2: Robust observer-based control concepts, LQG/LTR structure
 *   L3: Augmented state-space with integral states
 *   L4: LTR asymptotic recovery theorems
 *   L5: LQG/LTR synthesis, integral action design, anti-windup algorithms
 *   L6: Tracking and disturbance rejection with observer-based control
 *   L7: DC motor servo, quadrotor attitude control applications
 *   L8: LQG/LTR, robust observer-based control, time-varying observers
 *
 * References:
 *   Doyle & Stein, "Robustness with Observers" (IEEE TAC, 1979)
 *   Doyle & Stein, "Multivariable Feedback Design: Concepts for a
 *     Classical/Modern Synthesis" (IEEE TAC, 1981)
 *   Astrom & Hagglund, "PID Controllers" (1995) Ch. 3 — integrator windup
 *   Skogestad & Postlethwaite (2005) Ch. 4-5 — LTR
 *   Anderson & Moore (1990) — LQG
 *   MIT 6.245 / Stanford ENGR210B / ETH 151-0563
 */

#ifndef OBSERVER_CONTROL_ADVANCED_H
#define OBSERVER_CONTROL_ADVANCED_H

#include "observer_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Advanced Controller Data Types
 * ========================================================================= */

/**
 * @brief Observer-based controller with integral action.
 *
 * Augments the system with integrator states to achieve zero steady-state
 * error for constant reference tracking and disturbance rejection.
 *
 * Augmented system:
 *   dx/dt = A x + B u,    y = C x
 *   dx_i/dt = r - y        (integrator state)
 *
 * Augmented state: [x; x_i]
 * Controller: u = -K x̂ - K_i x_i
 */
typedef struct {
    ObserverBasedController *base; /**< Base observer controller */
    double *K_i;        /**< Integral gain (m×p) */
    double *x_i;        /**< Integrator state (p×1) */
    double *A_aug;      /**< Augmented system matrix ((n+p)×(n+p)) */
    double *B_aug;      /**< Augmented input matrix ((n+p)×m) */
    double *C_aug;      /**< Augmented output matrix (p×(n+p)) */
    int     n_aug;      /**< Augmented state dimension = n + p */
    int     has_integral; /**< 1 if integral action is configured */
} IntegralOBC;

/**
 * @brief Anti-windup configuration for observer-based controller.
 *
 * When the control signal saturates (due to actuator limits), the
 * integrator can wind up, causing large overshoots. Anti-windup
 * prevents this by feeding back the saturation error.
 */
typedef struct {
    int     enabled;    /**< 1 if anti-windup is active */
    double  u_min;      /**< Lower saturation limit */
    double  u_max;      /**< Upper saturation limit */
    double  K_aw;       /**< Anti-windup gain (back-calculation) */
    double *u_sat;      /**< Last saturated control signal */
    int     tracking_mode; /**< Use tracking (back-calculation) method */
} AntiWindup;

/**
 * @brief LQG/LTR controller structure.
 *
 * Linear Quadratic Gaussian with Loop Transfer Recovery.
 * Combines LQR state feedback with Kalman filter estimation,
 * optionally tuning for robustness recovery.
 */
typedef struct {
    ObserverBasedController *obc; /**< Underlying observer controller */
    double *K_lqr;      /**< LQR optimal gain */
    double *L_kf;       /**< Kalman filter gain */
    double *Q_lqr;      /**< LQR state weight */
    double *R_lqr;      /**< LQR control weight */
    double *Q_kf;       /**< Process noise covariance */
    double *R_kf;       /**< Measurement noise covariance */
    double  recovery_gain; /**< LTR tuning parameter (q → recovery) */
    int     ltr_type;   /**< 0 = LTR at input, 1 = LTR at output */
} LQGLTRController;

/**
 * @brief Time-varying observer configuration.
 *
 * For systems where the observer gain L(t) varies with time,
 * e.g., during startup or when model parameters change.
 * Implements the continuous-time time-varying Kalman-Bucy filter.
 */
typedef struct {
    double *L_current;  /**< Current observer gain (n×p) */
    double *P_current;  /**< Current error covariance (n×n) */
    double  t;          /**< Current time */
    int     is_initialized; /**< Whether the filter has been initialized */
} TimeVaryingObserver;

/* =========================================================================
 * L1/L5: Integral Observer-Based Controller
 * ========================================================================= */

/**
 * @brief Create an observer-based controller with integral action.
 *
 * Augments the plant model with integrators on the tracking error
 * to guarantee zero steady-state error for step references.
 *
 * @param obc  Base controller (must be allocated, system matrices set)
 * @return     Integral controller, or NULL on failure
 */
IntegralOBC* obc_advanced_create_integral(ObserverBasedController *obc);

/**
 * @brief Design both feedback and integral gains for the augmented system.
 *
 * Computes K_aug = [K, K_i] for the augmented system using pole placement.
 * The augmented system order is n + p.
 *
 * @param iobc        Integral controller
 * @param aug_poles   Desired augmented poles (n+p complex pairs)
 * @param n_poles     Number of poles = n + p
 * @return            0 on success
 */
int obc_advanced_design_integral(IntegralOBC *iobc,
                                  const double *aug_poles, int n_poles);

/**
 * @brief Update the integrator state based on tracking error.
 *
 * dx_i/dt = r - y  (continuous)  or  x_i += dt * (r - y) (discrete)
 */
void obc_advanced_integral_update(IntegralOBC *iobc,
                                   const double *r, const double *y);

/**
 * @brief Compute control with integral action.
 *
 * u = -K x̂ - K_i x_i + N r
 */
void obc_advanced_integral_control(const IntegralOBC *iobc,
                                    const double *r, double *u);

/**
 * @brief Full step with integral action: observe, integrate, control.
 */
void obc_advanced_integral_step(IntegralOBC *iobc,
                                 const double *y, const double *r,
                                 double *u);

/**
 * @brief Free the integral controller.
 */
void obc_advanced_free_integral(IntegralOBC *iobc);

/* =========================================================================
 * L5: Anti-Windup for Observer-Based Controllers
 * ========================================================================= */

/**
 * @brief Initialize anti-windup protection.
 *
 * @param aw  Anti-windup structure to initialize
 * @param m   Number of control inputs
 */
void obc_advanced_antiwindup_init(AntiWindup *aw, int m);

/**
 * @brief Apply saturation and anti-windup correction.
 *
 * Takes the computed control u_comp, applies saturation limits,
 * and returns the saturated control u_sat. If anti-windup is enabled,
 * adjusts the integrator state to prevent windup.
 *
 * @param aw      Anti-windup configuration
 * @param u_comp  Computed (unsaturated) control
 * @param u_sat   Output: saturated control
 * @param x_i     Integrator state (modified if anti-windup enabled)
 * @param m       Number of inputs
 */
void obc_advanced_saturate(AntiWindup *aw, const double *u_comp,
                            double *u_sat, double *x_i, int m);

/**
 * @brief Free anti-windup resources.
 */
void obc_advanced_antiwindup_free(AntiWindup *aw);

/* =========================================================================
 * L8: LQG/LTR Synthesis
 * ========================================================================= */

/**
 * @brief Create and initialize an LQG/LTR controller.
 *
 * @param n  System order
 * @param m  Number of inputs
 * @param p  Number of outputs
 * @return   Allocated LQGLTRController
 */
LQGLTRController* obc_advanced_lqg_ltr_create(int n, int m, int p);

/**
 * @brief Design the LQG/LTR controller.
 *
 * LTR at input (ltr_type=0):
 *   - Design K via LQR with nominal Q, R
 *   - Tune Kalman filter with Q_kf = Q_0 + q^2 B B^T
 *   - As q → ∞, the loop transfer recovers state-feedback properties
 *
 * LTR at output (ltr_type=1):
 *   - Design L via Kalman filter with nominal Q_kf, R_kf
 *   - Tune LQR with R_lqr = R_0 + ρ C C^T
 *   - As ρ → ∞, the loop transfer recovers Kalman filter properties
 *
 * Theorem (L4, Doyle-Stein 1979):
 *   For minimum-phase plants, full LTR is achievable asymptotically.
 *
 * @param lqg     Controller
 * @param A,B,C   System matrices
 * @param config  OBC configuration with Q,R,Qn,Rn set
 * @return        0 on success
 */
int obc_advanced_lqg_ltr_design(LQGLTRController *lqg,
                                 const double *A, const double *B,
                                 const double *C,
                                 const OBCConfig *config);

/**
 * @brief Update the LQG/LTR controller with recovery parameter.
 *
 * Re-designs L with the specified recovery gain.
 */
int obc_advanced_lqg_ltr_set_recovery(LQGLTRController *lqg,
                                       double recovery_gain);

/**
 * @brief Execute one step of the LQG/LTR controller.
 */
void obc_advanced_lqg_ltr_step(LQGLTRController *lqg,
                                const double *y, const double *r,
                                double *u);

/**
 * @brief Free the LQG/LTR controller.
 */
void obc_advanced_lqg_ltr_free(LQGLTRController *lqg);

/* =========================================================================
 * L5: Disturbance Observer
 * ========================================================================= */

/**
 * @brief Disturbance observer structure.
 *
 * Augments the observer to estimate an unknown input disturbance d.
 * Assumes the disturbance model: dd/dt = 0 (constant disturbance).
 *
 * Augmented system:
 *   [dx/dt]   [A  B_d] [x]   [B]
 *   [dd/dt] = [0   0 ] [d] + [0] u
 *   y = [C  0] [x; d]
 */
typedef struct {
    ObserverBasedController *obc; /**< Extended observer controller */
    double *d_hat;   /**< Disturbance estimate (m_d×1) */
    int     m_d;     /**< Number of disturbance inputs */
    double *B_d;     /**< Disturbance input matrix (n×m_d) */
    int     active;  /**< 1 if disturbance estimation is active */
} DisturbanceOBC;

/**
 * @brief Create a disturbance observer-based controller.
 *
 * @param obc  Base controller
 * @param B_d  Disturbance input matrix (n×m_d)
 * @param m_d  Number of disturbance inputs
 * @return     Disturbance observer controller
 */
DisturbanceOBC* obc_advanced_disturbance_create(
    ObserverBasedController *obc, const double *B_d, int m_d);

/**
 * @brief Update disturbance estimate from output measurement.
 *
 * Uses the augmented observer to estimate both state and disturbance.
 */
void obc_advanced_disturbance_update(DisturbanceOBC *dobc,
                                      const double *y, const double *u);

/**
 * @brief Compute control with disturbance compensation.
 *
 * u = -K x̂ - d_hat + r
 *
 * The disturbance estimate d_hat cancels the effect of the disturbance.
 */
void obc_advanced_disturbance_control(const DisturbanceOBC *dobc,
                                       const double *r, double *u);

/**
 * @brief Free the disturbance observer controller.
 */
void obc_advanced_disturbance_free(DisturbanceOBC *dobc);

/* =========================================================================
 * L8: Time-Varying Observer
 * ========================================================================= */

/**
 * @brief Initialize a time-varying observer with initial covariance.
 *
 * Uses continuous-time Kalman-Bucy filter equations:
 *   dP/dt = A P + P A^T + Q - P C^T R^{-1} C P
 *   L(t) = P(t) C^T R^{-1}
 *
 * @param tv    Time-varying observer (must be allocated)
 * @param P0    Initial error covariance (n×n)
 * @param Q     Process noise spectral density (n×n)
 * @param R     Measurement noise covariance (p×p)
 * @param A,C   System matrices
 * @param n,p   Dimensions
 * @return      0 on success
 */
int obc_advanced_tv_observer_init(TimeVaryingObserver *tv,
                                   const double *P0,
                                   const double *Q,
                                   const double *R,
                                   const double *A,
                                   const double *C,
                                   int n, int p);

/**
 * @brief Propagate the time-varying observer one time step.
 *
 * Integrates the Riccati equation for P(t) and updates L(t).
 */
int obc_advanced_tv_observer_step(TimeVaryingObserver *tv,
                                   const double *A, const double *C,
                                   const double *Q, const double *R,
                                   int n, int p, double dt);

/**
 * @brief Free the time-varying observer.
 */
void obc_advanced_tv_observer_free(TimeVaryingObserver *tv);

/* =========================================================================
 * L5: Set-Point Weighting and Two-Degree-of-Freedom Structure
 * ========================================================================= */

/**
 * @brief Two-degree-of-freedom (2DOF) observer-based controller.
 *
 * Separates the reference response from the disturbance response
 * by using different gains for the reference and feedback paths.
 *
 * Control law: u = K_r r - K x̂
 *
 * where K_r is designed for reference tracking and K for regulation.
 */
typedef struct {
    ObserverBasedController *obc;
    double *K_r;       /**< Reference feedforward gain (m×p) */
    int     has_2dof;  /**< 1 if 2DOF structure is configured */
} TwoDOF_OBC;

/**
 * @brief Configure a 2DOF observer-based controller.
 *
 * @param obc   Base controller
 * @param K_r   Reference feedforward gain (m×p)
 * @return      2DOF controller
 */
TwoDOF_OBC* obc_advanced_2dof_create(ObserverBasedController *obc,
                                      const double *K_r);

/**
 * @brief Compute 2DOF control law.
 *
 * u = K_r r - K x̂
 */
void obc_advanced_2dof_control(const TwoDOF_OBC *tdof,
                                const double *r, double *u);

/**
 * @brief Free the 2DOF controller.
 */
void obc_advanced_2dof_free(TwoDOF_OBC *tdof);

/* =========================================================================
 * L8: Robust Stability Analysis
 * ========================================================================= */

/**
 * @brief Compute the structured singular value bound for robust stability.
 *
 * Analyzes robustness to multiplicative input uncertainty.
 * Uses small-gain theorem: stability guaranteed if ||Δ||_∞ < 1/μ.
 *
 * @param obc    Controller
 * @param omega  Frequency (rad/s)
 * @param mu     Output: structured singular value upper bound
 * @return       0 on success
 */
int obc_advanced_robust_margin(const ObserverBasedController *obc,
                                double omega, double *mu);

/**
 * @brief Compute gain margin and phase margin of the equivalent
 *        SISO compensator.
 *
 * @param obc       Controller (SISO)
 * @param gm_dB     Output: gain margin in dB
 * @param pm_deg    Output: phase margin in degrees
 * @param w_pm      Output: phase crossover frequency
 * @param w_gm      Output: gain crossover frequency
 * @return          0 on success
 */
int obc_advanced_stability_margins(const ObserverBasedController *obc,
                                    double *gm_dB, double *pm_deg,
                                    double *w_pm, double *w_gm);

/* =========================================================================
 * L2: Utility
 * ========================================================================= */

/**
 * @brief Print integral controller configuration.
 */
void obc_advanced_print_integral(const IntegralOBC *iobc);

/**
 * @brief Print LQG/LTR controller configuration.
 */
void obc_advanced_print_lqg_ltr(const LQGLTRController *lqg);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_CONTROL_ADVANCED_H */