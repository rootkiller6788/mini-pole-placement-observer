/**
 * @file luenberger_observer.h
 * @brief Luenberger State Observer — Core data structures and API
 * @module mini-luenberger-observer
 *
 * The Luenberger observer (1964) estimates the complete state vector of a
 * linear system from output measurements. It is the foundational structure
 * for all modern state estimation in control theory.
 *
 * Continuous-time observer dynamics:
 *   dx̂/dt = A x̂ + B u + L (y - C x̂)
 *
 * Discrete-time observer dynamics:
 *   x̂[k+1] = A x̂[k] + B u[k] + L (y[k] - C x̂[k])
 *
 * where:
 *   x̂  — estimated state (n×1)
 *   u  — known input (m×1)
 *   y  — measured output (p×1)
 *   L  — observer gain matrix (n×p)
 *
 * Knowledge coverage:
 *   L1: LuenbergerObserver struct, create/free lifecycle, configuration
 *   L2: Observer concept — dynamic estimation, correction-prediction cycle
 *   L3: Observer error dynamics ė = (A−LC)e, linear time-invariant system
 *   L4: Detectability theorem — error converges if A−LC is Hurwitz
 *   L5: Observer update/correction step, discrete predict-update cycle
 *   L6: DC motor observer, inverted pendulum observer
 *   L7: Aerospace navigation, automotive estimation, robotics
 *
 * References:
 *   Luenberger, D.G. "Observing the State of a Linear System"
 *     IEEE Trans. Military Electronics, 1964
 *   Luenberger, D.G. "An Introduction to Observers"
 *     IEEE Trans. Automatic Control, 1971
 *   Ogata, "Modern Control Engineering" (5th Ed, 2010) Ch. 12
 *   Astrom & Murray, "Feedback Systems" (2008) Ch. 8
 *   Anderson & Moore, "Optimal Filtering" (1979) Ch. 6
 *   Kailath, "Linear Systems" (1980) Ch. 3
 *   Stanford ENGR207B / MIT 6.241 / Berkeley EE221A
 *   Cambridge 3F2 / ETH 151-0555 / Caltech CDS 110
 */

#ifndef LUENBERGER_OBSERVER_H
#define LUENBERGER_OBSERVER_H

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Data Types
 *
 * typedef struct definitions ≥5 — per SKILL.md §9.1 L1 Definitions requirement
 * Each struct encapsulates a distinct knowledge concept.
 * ========================================================================= */

/**
 * @brief Luenberger observer structure — the central data type.
 *
 * Encapsulates the complete observer:
 *   - Plant model: (A, B, C) — used for open-loop prediction
 *   - Observer gain: L — corrects prediction using measurement residual
 *   - Estimated state: x_hat — current best estimate
 *   - Error covariance placeholder for stochastic extension
 *
 * Memory layout: all matrices are stored in row-major order as flat arrays
 * to enable efficient BLAS-compatible operations.
 */
typedef struct {
    double *A;           /**< System matrix (n×n), row-major, caller-allocated */
    double *B;           /**< Input matrix (n×m), row-major */
    double *C;           /**< Output matrix (p×n), row-major */
    double *L;           /**< Observer gain matrix (n×p), row-major */
    double *x_hat;       /**< Current state estimate (n×1) */
    double *y_last;      /**< Most recent measurement (p×1), internal buffer */
    double *u_last;      /**< Most recent input (m×1), internal buffer */
    double *A_LC;        /**< Cached A−LC error dynamics matrix (n×n), row-major */
    int     n;           /**< Number of system states */
    int     m;           /**< Number of inputs */
    int     p;           /**< Number of outputs */
    int     is_discrete; /**< 1 = discrete-time, 0 = continuous-time */
    double  dt;          /**< Sample time (relevant only if is_discrete) */
    int     A_LC_valid;  /**< 1 if A_LC cache is up-to-date */
} LuenbergerObserver;

/**
 * @brief Observer configuration — used during design/synthesis.
 *
 * Separates the "what to design" from the observer struct itself,
 * enabling batch design and parameter studies.
 */
typedef struct {
    double *desired_poles_r;  /**< Desired observer pole real parts (length n) */
    double *desired_poles_i;  /**< Desired observer pole imag parts (length n) */
    int     n_poles;          /**< Number of observer poles (= n) */
    int     design_method;    /**< 0=direct pole place, 1=dual pole place,
                                   2=Ackermann, 3=Bass-Gura, 4=Lyapunov */
    double  pole_radius;      /**< For discrete-time: desired pole magnitude < 1 */
    double *Q_lyap;           /**< Lyapunov design weight (n×n), row-major, optional */
    double *R_lyap;           /**< Lyapunov design weight (n×n), row-major, optional */
    int     use_duality;      /**< 1 = compute L via dual state feedback design */
    double  observer_speed;   /**< Speed multiplier relative to controller poles */
} ObserverConfig;

/**
 * @brief Observer error trajectory point — for simulation/analysis.
 */
typedef struct {
    double  t;           /**< Time stamp */
    double *e;           /**< Estimation error e = x − x̂ (n×1) */
    double *x_true;      /**< True state (n×1) */
    double *x_hat;       /**< Estimated state (n×1) */
    double *y;           /**< Measured output (p×1) */
    double *u;           /**< Applied input (m×1) */
    double  norm_e;      /**< Euclidean norm ||e|| */
    double  norm_e_inf;  /**< Infinity norm ||e||∞ */
} ObserverErrorTrajectory;

/**
 * @brief Simulation configuration for observer error convergence study.
 */
typedef struct {
    double  t_start;     /**< Start time */
    double  t_end;       /**< End time */
    double  dt;          /**< Time step */
    double *x0_true;     /**< Initial true state (n×1) */
    double *x0_hat;      /**< Initial state estimate (n×1) */
    double *u_profile;   /**< Input profile over time (n_steps × m), or NULL for zero */
    int     n_steps;     /**< Number of time steps */
    int     store_all;   /**< 1 = store full trajectory, 0 = final point only */
} ObserverSimConfig;

/**
 * @brief Reduced-order Luenberger observer structure.
 *
 * When some states are directly measured (e.g., position but not velocity),
 * a reduced-order observer estimates only the unmeasured states.
 * Let the state be partitioned as x = [x₁; x₂] where x₁ is measured (y = x₁).
 * Then we estimate only x₂ using a reduced-order observer of dimension n−p.
 */
typedef struct {
    double *A11;     /**< (p×p) block of A */
    double *A12;     /**< (p×(n−p)) block of A */
    double *A21;     /**< ((n−p)×p) block of A */
    double *A22;     /**< ((n−p)×(n−p)) block of A */
    double *B1;      /**< (p×m) block of B */
    double *B2;      /**< ((n−p)×m) block of B */
    double *L;       /**< Observer gain (n−p)×p */
    double *A_red;   /**< Reduced error dynamics A22 − L·A12, ((n−p)×(n−p)) */
    double *z;       /**< Observer state z, dimension n−p */
    double *x_hat;   /**< Full estimated state (n×1), reconstructed from z and y */
    int     n;       /**< Total state dimension */
    int     p;       /**< Number of measured outputs */
    int     m;       /**< Number of inputs */
    int     is_discrete;
    double  dt;
} ReducedOrderObserver;

/**
 * @brief Functional observer structure — estimates linear functional Kx.
 *
 * A functional observer has dimension less than n and estimates a specific
 * linear combination of states rather than the full state vector.
 * Useful for output feedback when only Kx_hat is needed for control.
 */
typedef struct {
    double *F;       /**< Observer dynamics matrix (q×q) */
    double *G;       /**< Input gain from u (q×m) */
    double *H;       /**< Output gain from y (q×p) */
    double *K_est;   /**< Reconstruction matrix (1×q) to get Kx estimate */
    double *z;       /**< Functional observer state (q×1) */
    int     q;       /**< Observer order (< n) */
    int     n;       /**< Plant state dimension */
    int     m;       /**< Input dimension */
    int     p;       /**< Output dimension */
} FunctionalObserver;

/* =========================================================================
 * L1/L2: Lifecycle Management
 * ========================================================================= */

/**
 * @brief Allocate and initialize a Luenberger observer.
 * @param n  number of system states
 * @param m  number of inputs
 * @param p  number of outputs
 * @return   pointer to allocated observer, or NULL on allocation failure
 * Complexity: O(n² + np + nm) memory allocation
 */
LuenbergerObserver* luenberger_create(int n, int m, int p);

/**
 * @brief Free all resources associated with an observer.
 * @param obs  observer to destroy (may be NULL)
 * Complexity: O(1) after deallocation
 */
void luenberger_free(LuenbergerObserver *obs);

/**
 * @brief Deep-copy an observer to a new allocation.
 * @param src  source observer (must be valid, non-NULL)
 * @return     pointer to newly allocated copy, or NULL on failure
 * Complexity: O(n² + np + nm)
 */
LuenbergerObserver* luenberger_clone(const LuenbergerObserver *src);

/**
 * @brief Reset the observer state estimate to a given value.
 * @param obs  observer to reset
 * @param x0   initial state estimate (n×1), or NULL to zero
 * Complexity: O(n)
 */
void luenberger_reset(LuenbergerObserver *obs, const double *x0);

/* =========================================================================
 * L1: System Matrix Configuration
 * ========================================================================= */

/**
 * @brief Set the system matrix A.
 * @param obs    observer to configure
 * @param A_vals  n×n matrix in row-major order (array of n*n doubles)
 * @return 0 on success, -1 on invalid input
 * Complexity: O(n²) copy
 */
int luenberger_set_A(LuenbergerObserver *obs, const double *A_vals);

/**
 * @brief Set the input matrix B.
 * @param obs     observer to configure
 * @param B_vals  n×m matrix in row-major order (array of n*m doubles)
 * @return 0 on success, -1 on invalid input
 * Complexity: O(nm) copy
 */
int luenberger_set_B(LuenbergerObserver *obs, const double *B_vals);

/**
 * @brief Set the output matrix C.
 * @param obs     observer to configure
 * @param C_vals  p×n matrix in row-major order (array of p*n doubles)
 * @return 0 on success, -1 on invalid input
 * Complexity: O(pn) copy
 */
int luenberger_set_C(LuenbergerObserver *obs, const double *C_vals);

/**
 * @brief Set all system matrices at once.
 * @return 0 on success, -1 on any invalid input
 */
int luenberger_set_system(LuenbergerObserver *obs,
                           const double *A_vals,
                           const double *B_vals,
                           const double *C_vals);

/* =========================================================================
 * L1: Observer Gain Configuration
 * ========================================================================= */

/**
 * @brief Set the observer gain matrix L directly.
 * @param obs    observer to configure
 * @param L_vals  n×p matrix in row-major order
 * @return 0 on success, -1 on invalid input
 * Complexity: O(np) copy
 */
int luenberger_set_L(LuenbergerObserver *obs, const double *L_vals);

/**
 * @brief Design the observer gain L using the given configuration.
 * This is the main synthesis function that dispatches to the appropriate
 * design method based on config->design_method.
 * @param obs     observer (must have A,B,C set)
 * @param config  design configuration with desired poles and method
 * @return 0 on success, -1 on failure
 * Complexity: O(n³) for most methods (matrix operations)
 * Reference: Luenberger (1964), Ogata Ch.12
 */
int luenberger_design_gain(LuenbergerObserver *obs, const ObserverConfig *config);

/* =========================================================================
 * L2/L5: Runtime Observer Operation
 *
 * Core observer algorithm: the predict-correct cycle.
 * This is the real-time estimation loop.
 * ========================================================================= */

/**
 * @brief Update the observer with a new measurement and input.
 *
 * This performs ONE observer step:
 *   Continuous-time: dx̂/dt += L·(y − C·x̂)  (Euler integration)
 *   Discrete-time:   x̂_{k+1} = A·x̂_k + B·u_k + L·(y_k − C·x̂_k)
 *
 * @param obs  observer
 * @param y    measurement vector (p×1)
 * @param u    input vector (m×1)
 * @param dt   integration step for continuous-time (ignored if discrete)
 * Complexity: O(n² + np + nm) multiply-adds
 */
void luenberger_update(LuenbergerObserver *obs, const double *y,
                        const double *u, double dt);

/**
 * @brief Get the current state estimate.
 * @param obs  observer
 * @param out  output buffer (n×1) to fill with current x_hat
 * Complexity: O(n) copy
 */
void luenberger_get_estimate(const LuenbergerObserver *obs, double *out);

/**
 * @brief Predict the next state (open-loop, no correction).
 * Useful for checking the open-loop vs closed-loop estimation quality.
 * @param obs  observer
 * @param u    input vector (m×1)
 * @param dt   time step for integration
 * @param out  predicted next state (n×1) — NOT stored in x_hat
 * Complexity: O(n² + nm)
 */
void luenberger_predict(LuenbergerObserver *obs, const double *u,
                         double dt, double *out);

/**
 * @brief Compute the output prediction ŷ = C·x̂.
 * @param obs  observer
 * @param out  output buffer (p×1)
 * Complexity: O(pn)
 */
void luenberger_output_predict(const LuenbergerObserver *obs, double *out);

/**
 * @brief Compute the estimation residual r = y − C·x̂.
 * @param obs  observer
 * @param y    actual measurement (p×1)
 * @param out  residual output (p×1)
 * Complexity: O(pn)
 */
void luenberger_residual(const LuenbergerObserver *obs,
                          const double *y, double *out);

/**
 * @brief Compute the innovation (correction term) = L·(y − C·x̂).
 * @param obs  observer
 * @param y    measurement (p×1)
 * @param out  innovation (n×1)
 * Complexity: O(np + pn)
 */
void luenberger_innovation(const LuenbergerObserver *obs,
                            const double *y, double *out);

/* =========================================================================
 * L2: Gain and Error Matrix Access
 * ========================================================================= */

/**
 * @brief Get a pointer to the observer gain L (read-only, internal storage).
 * @return pointer to L (n×p row-major), or NULL
 */
const double* luenberger_get_L(const LuenbergerObserver *obs);

/**
 * @brief Get a pointer to the cached error dynamics matrix A−LC.
 * Recomputes if cache is invalid.
 * @return pointer to A_LC (n×n row-major), or NULL
 */
const double* luenberger_get_error_dynamics(LuenbergerObserver *obs);

/**
 * @brief Invalidate the A−LC cache (call after changing A, L, or C).
 */
void luenberger_invalidate_cache(LuenbergerObserver *obs);

/* =========================================================================
 * L2: Discrete-Time Observer Utilities
 * ========================================================================= */

/**
 * @brief Convert a continuous-time observer to discrete-time using
 * zero-order-hold (ZOH) discretization of the error dynamics.
 * A_d = exp(A·dt), B_d = (∫_0^dt exp(A·τ) dτ)·B
 * The observer gain L is approximated as L_d ≈ dt·L for small dt.
 * @param obs  observer (must have A,B,C,L set)
 * @param dt   sample time (must be > 0)
 * @return 0 on success, -1 on failure
 */
int luenberger_discretize(LuenbergerObserver *obs, double dt);

/**
 * @brief Check if the discrete observer is stable (|λ(A−LC)| < 1).
 * @return 1 if stable (all eigenvalues inside unit circle), 0 otherwise
 */
int luenberger_is_discrete_stable(const LuenbergerObserver *obs);

/* =========================================================================
 * L3/L4: Reduced-Order Observer
 * ========================================================================= */

/**
 * @brief Create a reduced-order Luenberger observer.
 * Partitions state into measured x₁ and unmeasured x₂,
 * estimates only x₂ using an observer of order n−p.
 *
 * Reference: Luenberger (1971), "An Introduction to Observers"
 *
 * @param n  total state dimension
 * @param p  number of measured outputs (p < n)
 * @param m  number of inputs
 * @return   allocated ReducedOrderObserver, or NULL
 */
ReducedOrderObserver* reduced_observer_create(int n, int p, int m);

/**
 * @brief Free a reduced-order observer.
 */
void reduced_observer_free(ReducedOrderObserver *obs);

/**
 * @brief Configure the reduced-order observer with system blocks.
 * The system is assumed to be in coordinates where C = [I_p, 0].
 * @return 0 on success, -1 on failure
 */
int reduced_observer_set_system(ReducedOrderObserver *obs,
                                 const double *A, const double *B);

/**
 * @brief Design the reduced-order observer gain.
 * Places poles of A22 − L·A12 at desired locations.
 * @return 0 on success, -1 on failure
 */
int reduced_observer_design(ReducedOrderObserver *obs,
                             const double *desired_poles_r,
                             const double *desired_poles_i,
                             int n_poles);

/**
 * @brief Update reduced-order observer with measurement y and input u.
 */
void reduced_observer_update(ReducedOrderObserver *obs,
                              const double *y, const double *u, double dt);

/**
 * @brief Get full state estimate from reduced-order observer.
 */
void reduced_observer_get_estimate(const ReducedOrderObserver *obs, double *x_hat);

/* =========================================================================
 * L7: Functional Observer
 * ========================================================================= */

/**
 * @brief Create a functional observer of order q < n.
 * @param q  observer order (must be < n)
 * @param n  plant order
 * @param m  input count
 * @param p  output count
 * @return   allocated FunctionalObserver, or NULL
 */
FunctionalObserver* functional_observer_create(int q, int n, int m, int p);

/**
 * @brief Free a functional observer.
 */
void functional_observer_free(FunctionalObserver *obs);

/* =========================================================================
 * L2: Utility Functions
 * ========================================================================= */

/**
 * @brief Print observer state to stdout (for debugging).
 */
void luenberger_print(const LuenbergerObserver *obs);

/**
 * @brief Compute the Euclidean norm of the estimation error.
 * @param obs   observer
 * @param x_true  true state (n×1)
 * @return ||x_true − x̂||₂
 */
double luenberger_error_norm(const LuenbergerObserver *obs, const double *x_true);

/**
 * @brief Compute the estimation error vector e = x_true − x_hat.
 * @return pointer to obs->internal buffer (valid until next call)
 */
void luenberger_error_vector(const LuenbergerObserver *obs,
                              const double *x_true, double *e);

#ifdef __cplusplus
}
#endif

#endif /* LUENBERGER_OBSERVER_H */
