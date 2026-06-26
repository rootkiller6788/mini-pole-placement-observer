/**
 * @file observer_control.h
 * @brief Observer-Based Control — Core data structures and synthesis API
 * @module mini-observer-based-control
 *
 * Observer-based control combines a state feedback gain K with a state
 * observer (Luenberger observer gain L) to form a dynamic output feedback
 * controller. The observer estimates the plant state from output measurements,
 * and the estimated state is used for feedback.
 *
 * Knowledge coverage:
 *   L1: ObserverBasedController struct, configuration, system representation
 *   L2: Output feedback control structure, estimation-control fusion
 *   L3: Augmented state-space dynamics (plant + observer error)
 *   L4: Separation principle — closed-loop eigenvalue decoupling
 *   L5: Synthesis algorithms (pole placement + observer design combined)
 *   L6: Output feedback control of canonical systems
 *
 * Controller structure:
 *   Plant:    dx/dt = A x + B u,   y = C x
 *   Observer: dx̂/dt = A x̂ + B u + L (y - C x̂)
 *   Control:  u = -K x̂ + r
 *
 * References:
 *   Luenberger, "Observing the State of a Linear System" (IEEE T-Mil, 1964)
 *   Anderson & Moore, "Optimal Control: Linear Quadratic Methods" (1990)
 *   Ogata, "Modern Control Engineering" (5th Ed, 2010) Ch. 12
 *   Astrom & Murray, "Feedback Systems" (2008) Ch. 8
 *   Stanford ENGR207B / MIT 6.241 / Berkeley EE221A
 */

#ifndef OBSERVER_CONTROL_H
#define OBSERVER_CONTROL_H

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Data Types
 * ========================================================================= */

/**
 * @brief Observer-Based Controller structure.
 *
 * Encapsulates the complete output feedback controller:
 *   - System model: (A, B, C)
 *   - State feedback gain: K  (u = -K x̂)
 *   - Observer gain: L  (corrects estimate using y - C x̂)
 *   - Internal estimated state: x̂
 *   - Prefilter: N  (for reference tracking)
 */
typedef struct {
    double *A;            /**< System matrix (n×n), row-major */
    double *B;            /**< Input matrix (n×m), row-major */
    double *C;            /**< Output matrix (p×n), row-major */
    double *K;            /**< State feedback gain (m×n), row-major */
    double *L;            /**< Observer gain (n×p), row-major */
    double *x_hat;        /**< Current state estimate (n×1) */
    double *N;            /**< Prefilter for reference tracking (m×p), optional */
    int    n;             /**< Number of system states */
    int    m;             /**< Number of inputs */
    int    p;             /**< Number of outputs */
    int    has_prefilter; /**< 1 if prefilter N is computed */
    double dt;            /**< Sample time (0 = continuous-time) */
    int    is_discrete;   /**< 1 if discrete-time controller */
} ObserverBasedController;

/**
 * @brief Controller synthesis configuration.
 */
typedef struct {
    double *cl_poles;     /**< Desired closed-loop poles (real/imag pairs, 2n values) */
    int    n_cl_poles;    /**< Number of closed-loop poles (= n) */
    double *ob_poles;     /**< Desired observer poles (real/imag pairs, 2n values) */
    int    n_ob_poles;    /**< Number of observer poles (= n) */
    double ob_speed_factor; /**< Observer speed multiplier (>1 = faster observer) */
    int    method;        /**< 0=pole placement, 1=LQR+K, 2=LQR+Kalman */
    double *Q;            /**< LQR state weight (n×n) if method>=1 */
    double *R;            /**< LQR control weight (m×m) if method>=1 */
    double *Qn;           /**< Process noise covariance (n×n) if method==2 */
    double *Rn;           /**< Measurement noise covariance (p×p) if method==2 */
    int    auto_ob_poles; /**< If 1, compute ob_poles from cl_poles * speed_factor */
} OBCConfig;

/**
 * @brief Simulation trajectory point.
 */
typedef struct {
    double t;
    double *x;
    double *x_hat;
    double *y;
    double *u;
    double *e;
    double *r;
} OBCSimStep;

/**
 * @brief Simulation configuration.
 */
typedef struct {
    double t_start;
    double t_end;
    double dt;
    double *x0;
    double *x_hat0;
    double *r;
    int    max_steps;
} OBCSimConfig;

/* =========================================================================
 * L1/L2: Lifecycle
 * ========================================================================= */

ObserverBasedController* obc_create(int n, int m, int p);
void obc_free(ObserverBasedController *obc);
ObserverBasedController* obc_clone(const ObserverBasedController *src);

/* =========================================================================
 * L1: System Matrix Configuration
 * ========================================================================= */

int obc_set_A(ObserverBasedController *obc, const double *A_vals);
int obc_set_B(ObserverBasedController *obc, const double *B_vals);
int obc_set_C(ObserverBasedController *obc, const double *C_vals);
int obc_set_system(ObserverBasedController *obc,
                    const double *A_vals,
                    const double *B_vals,
                    const double *C_vals);

/* =========================================================================
 * L2/L5: Controller Synthesis
 * ========================================================================= */

int obc_design(ObserverBasedController *obc, const OBCConfig *config);
int obc_design_feedback_gain(ObserverBasedController *obc,
                              const double *desired_poles, int n_poles);
int obc_design_observer_gain(ObserverBasedController *obc,
                              const double *desired_poles, int n_poles);

/* =========================================================================
 * L2/L5: Runtime Operation
 * ========================================================================= */

void obc_observer_update(ObserverBasedController *obc,
                          const double *y, const double *u);
void obc_compute_control(const ObserverBasedController *obc,
                          const double *r, double *u);
void obc_step(ObserverBasedController *obc,
               const double *y, const double *r, double *u);
void obc_reset(ObserverBasedController *obc, const double *x0);

/* =========================================================================
 * L3: Error Dynamics and Stability Analysis
 * ========================================================================= */

double obc_estimate_error(const ObserverBasedController *obc,
                           const double *x_true);
int obc_eigenvalues(const double *A, int n, double *eig_re, double *eig_im,
                     int max_iter);
int obc_is_hurwitz(const double *A, int n, double tol);
int obc_observer_is_stable(const ObserverBasedController *obc);
int obc_observer_eigenvalues(const ObserverBasedController *obc,
                              double *eig_re, double *eig_im);
int obc_closed_loop_eigenvalues(const ObserverBasedController *obc,
                                 double *eig_re, double *eig_im);
double obc_verify_separation(const ObserverBasedController *obc);

/* =========================================================================
 * L4/L5: Prefilter Design
 * ========================================================================= */

int obc_design_prefilter(ObserverBasedController *obc);
int obc_steady_state_output(const ObserverBasedController *obc,
                             const double *r, double *y_ss);

/* =========================================================================
 * L5: Closed-Loop Simulation
 * ========================================================================= */

OBCSimStep* obc_simulate(ObserverBasedController *obc,
                          const double *plant_A,
                          const double *plant_B,
                          const double *plant_C,
                          const OBCSimConfig *config,
                          int *num_steps);
void obc_sim_free(OBCSimStep *steps, int num_steps);

/* =========================================================================
 * L2: Discrete-Time Conversion
 * ========================================================================= */

int obc_discretize(ObserverBasedController *obc, double dt);

/* =========================================================================
 * L3: Utility
 * ========================================================================= */

void obc_print(const ObserverBasedController *obc);
double obc_vec_norm_diff(const double *a, const double *b, int n);
void obc_mat_vec_mul(const double *A, const double *x,
                      double *y, int rows, int cols);
int obc_mat_mat_mul(const double *A, const double *B, double *C,
                     int m, int k, int n);
int obc_expm(const double *A, int n, double *result);
int obc_linear_solve(double *A, double *b, int n);
int obc_matrix_inverse(const double *A, int n, double *invA);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_CONTROL_H */