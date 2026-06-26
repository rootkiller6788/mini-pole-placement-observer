/**
 * @file observer_error_dynamics.h
 * @brief Luenberger Observer Error Dynamics — Stability and Convergence Analysis
 * @module mini-luenberger-observer
 *
 * The estimation error is defined as e(t) = x(t) − x̂(t).
 * Its dynamics are governed by the homogeneous linear system:
 *
 *   Continuous:  ė(t) = (A − LC)·e(t)
 *   Discrete:    e[k+1] = (A − LC)·e[k]
 *
 * This module provides complete analysis of observer error dynamics including
 * eigenvalue computation, stability verification (Hurwitz/Schur), Lyapunov
 * analysis, convergence rate bounds, and error norm evolution.
 *
 * Knowledge coverage:
 *   L1: Error dynamics definition, error vector, error norm
 *   L2: Convergence concept — error decays to zero with rate λ_min(Re(λ))
 *   L3: Eigenvalue analysis of A−LC, characteristic polynomial, matrix exponential
 *   L4: Hurwitz theorem (continuous), Schur theorem (discrete),
 *        Lyapunov stability theorem, detectability condition
 *   L5: Numerical eigenvalue computation (QR algorithm, power iteration),
 *        error norm integration, convergence rate extraction
 *   L7: Error analysis for aerospace navigation (GPS-INS fusion error bounds)
 *
 * References:
 *   Luenberger (1964, 1971) — Observer error dynamics
 *   Ogata (2010) Ch.12 — Observer stability analysis
 *   Kailath (1980) Ch.3 — Observer error covariance propagation
 *   Anderson & Moore (1979) Ch.6 — Lyapunov analysis of observers
 *   Lancaster & Tismenetsky, "The Theory of Matrices" (1985) — Eigenvalue theory
 */

#ifndef OBSERVER_ERROR_DYNAMICS_H
#define OBSERVER_ERROR_DYNAMICS_H

#include "luenberger_observer.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Error Dynamics Core Definitions
 * ========================================================================= */

/**
 * @brief Error system parameters — characterizes the observer error behavior.
 */
typedef struct {
    double *A_LC;            /**< Error dynamics matrix (n×n), row-major */
    double *eig_real;        /**< Eigenvalue real parts (n values) */
    double *eig_imag;        /**< Eigenvalue imaginary parts (n values) */
    int     n;               /**< System order */
    double  spectral_abscissa; /**< max(Re(λ_i)) — determines asymptotic decay rate */
    double  spectral_radius;   /**< max(|λ_i|) — for discrete-time stability */
    double  condition_number;  /**< Eigenvector matrix condition number */
    int     is_hurwitz;      /**< 1 if all Re(λ) < 0 (continuous-time stable) */
    int     is_schur;        /**< 1 if all |λ| < 1 (discrete-time stable) */
    double  settling_time_est; /**< Estimated settling time: −4/spectral_abscissa */
    double  damping_min;     /**< Minimum damping ratio among complex eigenvalues */
    double  dominant_pole;   /**< Slowest eigenvalue magnitude (dominant dynamics) */
} ErrorDynamics;

/**
 * @brief Error norm trajectory for transient analysis.
 */
typedef struct {
    double *time;            /**< Time points (num_pts values) */
    double *norm_2;          /**< Euclidean norm ||e(t)||₂ at each time */
    double *norm_inf;        /**< Infinity norm ||e(t)||∞ at each time */
    double *norm_1;          /**< 1-norm ||e(t)||₁ at each time */
    double *lyapunov_value;  /**< V(e) = eᵀPe value (if P is available) */
    int     num_pts;         /**< Number of time points */
    double  overshoot;       /**< Peak error / initial error — "estimation overshoot" */
    double  peak_time;       /**< Time at which peak error occurs */
    double  five_percent_time; /**< Time when error falls below 5% of initial */
} ErrorTrajectory;

/**
 * @brief Lyapunov analysis results for the observer error system.
 */
typedef struct {
    double *P;               /**< Lyapunov matrix (n×n), row-major */
    double *Q;               /**< Weighting matrix Q (n×n), row-major */
    int     n;               /**< System order */
    double  lambda_min_P;    /**< Minimum eigenvalue of P — bound on ||e||² */
    double  lambda_max_P;    /**< Maximum eigenvalue of P — bound on ||e||² */
    double  alpha_decay;     /**< Exponential decay rate from Lyapunov inequality */
    double  eig_min_P;       /**< Minimum eigenvalue of P */
    double  eig_max_P;       /**< Maximum eigenvalue of P */
    int     is_positive_def; /**< 1 if P > 0 (valid Lyapunov solution) */
    double  overshoot_bound; /**< Guaranteed bound: ||e(t)|| ≤ γ·e^{−αt}·||e(0)|| */
} LyapunovAnalysis;

/* =========================================================================
 * L1: Error Dynamics Computation
 * ========================================================================= */

/**
 * @brief Compute the observer error dynamics matrix A_LC = A − L·C.
 * Stores result in the provided buffer, and also caches in obs->A_LC.
 *
 * @param obs      observer with A, L, C set
 * @param A_LC_out output buffer (n×n), or NULL to just update cache
 * @return 0 on success, -1 on dimension mismatch
 * Complexity: O(n²p)
 */
int error_dynamics_compute(const LuenbergerObserver *obs, double *A_LC_out);

/**
 * @brief Initialize an ErrorDynamics structure from A_LC.
 * Must be freed with error_dynamics_free().
 * @param A_LC  error dynamics matrix (n×n)
 * @param n     system order
 * @return      pointer to allocated ErrorDynamics, or NULL
 */
ErrorDynamics* error_dynamics_create(const double *A_LC, int n);

/**
 * @brief Free an ErrorDynamics structure.
 */
void error_dynamics_free(ErrorDynamics *ed);

/* =========================================================================
 * L3/L4: Eigenvalue Analysis
 *
 * The eigenvalues of (A−LC) determine:
 *   - Stability: all Re(λ) < 0 ⇒ error → 0 as t → ∞
 *   - Convergence rate: faster decay with more negative Re(λ)
 *   - Oscillation: imaginary parts cause oscillatory error convergence
 * ========================================================================= */

/**
 * @brief Compute all eigenvalues of A−LC using the QR algorithm.
 *
 * Implements the Francis QR iteration with double-shift for complex pairs.
 * This is the industry-standard method for dense eigenvalue computation.
 *
 * Theorem (Francis, 1961): The QR algorithm converges to a quasi-upper-triangular
 * form with eigenvalues on the diagonal blocks.
 *
 * @param A_LC    input matrix (n×n) — MODIFIED in-place (working copy)
 * @param n       dimension
 * @param eig_re  output: real parts of eigenvalues
 * @param eig_im  output: imaginary parts of eigenvalues
 * @param max_iter maximum QR iterations (suggest 100*n)
 * @return 0 on convergence, -1 if max iterations exceeded
 * Complexity: O(n³) per iteration, O(n³) total typical
 */
int error_dynamics_eigenvalues_QR(double *A_LC, int n,
                                   double *eig_re, double *eig_im,
                                   int max_iter);

/**
 * @brief Compute eigenvalues using the simpler Power + Deflation method.
 * Suitable for well-conditioned matrices. Finds dominant eigenvalue first.
 *
 * @param A      input matrix (n×n) — NOT modified
 * @param n      dimension
 * @param eig_re output: real parts
 * @param eig_im output: imaginary parts
 * @param max_iter per-eigenvalue iterations
 * @return 0 on success, -1 on singular/degenerate case
 * Complexity: O(k·n²) per eigenvalue, where k = iterations to convergence
 */
int error_dynamics_eigenvalues_power(const double *A, int n,
                                      double *eig_re, double *eig_im,
                                      int max_iter);

/**
 * @brief Compute all eigenvalues of a real matrix using the
 * Hessenberg reduction + QR algorithm combination.
 * This is the most robust method for dense real matrices.
 *
 * @param A      input matrix (n×n) — MODIFIED in-place
 * @param n      dimension
 * @param eig_re output real parts
 * @param eig_im output imaginary parts
 * @param tol    convergence tolerance
 * @param max_iter maximum iterations before declaring non-convergence
 * @return number of converged eigenvalues, or −1 on failure
 */
int error_dynamics_eigenvalues(double *A, int n,
                                double *eig_re, double *eig_im,
                                double tol, int max_iter);

/**
 * @brief Compute the spectral abscissa = max_i Re(λ_i).
 * Negative ⇒ continuous-time stability. More negative ⇒ faster convergence.
 * @return spectral abscissa value
 */
double error_dynamics_spectral_abscissa(const double *A_LC, int n);

/**
 * @brief Compute the spectral radius = max_i |λ_i|.
 * < 1 ⇒ discrete-time stability. Smaller ⇒ faster convergence.
 * @return spectral radius value
 */
double error_dynamics_spectral_radius(const double *A_LC, int n);

/**
 * @brief Compute the condition number of the eigenvector matrix.
 * High condition number ⇒ eigenvalues are sensitive to perturbations.
 * @return condition number estimate
 */
double error_dynamics_condition_number(const double *A_LC, int n);

/* =========================================================================
 * L4: Stability Verification — Fundamental Theorems
 *
 * Theorem (Luenberger Observer Error Stability):
 *   If (A, C) is detectable, there exists L such that A−LC is Hurwitz.
 *   The error dynamics ė = (A−LC)·e are then asymptotically stable.
 *
 * Theorem (Duality):
 *   Observer design for (A, C) is dual to state feedback design for (Aᵀ, Cᵀ).
 *   L = Kᵀ where K is the state feedback gain that stabilizes (Aᵀ, Cᵀ).
 * ========================================================================= */

/**
 * @brief Check if the error dynamics matrix is Hurwitz (all Re(λ) < 0).
 *
 * Uses the Routh-Hurwitz criterion on the characteristic polynomial
 * for small n (≤5), and eigenvalue computation for larger n.
 *
 * Theorem (Routh-Hurwitz, 1877/1895):
 *   All roots of a real polynomial have negative real parts iff
 *   all leading principal minors of the Hurwitz matrix are positive.
 *
 * @param A_LC  error dynamics matrix (n×n)
 * @param n     dimension
 * @param tol   tolerance for negativity check (typical: 1e-8)
 * @return 1 if Hurwitz, 0 otherwise
 */
int error_dynamics_is_hurwitz(const double *A_LC, int n, double tol);

/**
 * @brief Check if the error dynamics matrix is Schur (all |λ| < 1).
 *
 * Uses the Schur-Cohn criterion for discrete-time stability.
 *
 * @param A_LC  error dynamics matrix (n×n)
 * @param n     dimension
 * @param tol   tolerance
 * @return 1 if Schur stable, 0 otherwise
 */
int error_dynamics_is_schur(const double *A_LC, int n, double tol);

/**
 * @brief Compute the Routh-Hurwitz array for the characteristic polynomial
 * of A_LC and verify all first-column entries are positive.
 *
 * @param coeff  characteristic polynomial coefficients: coeff[0]*λⁿ + ... + coeff[n]
 *               (coeff[0] must be positive)
 * @param n      polynomial degree
 * @return 1 if all first-column entries > 0, 0 otherwise
 */
int routh_hurwitz_check(const double *coeff, int n);

/**
 * @brief Verify detectability: a pair (A, C) is detectable if the
 * unobservable modes are stable. Uses the Popov-Belevitch-Hautus (PBH) test.
 *
 * Theorem (PBH Detectability Test):
 *   (A, C) is detectable iff rank([λI−A; C]) = n for all λ with Re(λ) ≥ 0.
 *
 * @param A    system matrix (n×n)
 * @param C    output matrix (p×n)
 * @param n    state dimension
 * @param p    output dimension
 * @param tol  rank tolerance
 * @return 1 if detectable, 0 otherwise
 */
int detectability_pbh_test(const double *A, const double *C, int n, int p, double tol);

/* =========================================================================
 * L4: Lyapunov Stability Analysis for Observer Error
 *
 * Theorem (Lyapunov, 1892, for linear systems):
 *   A_LC is Hurwitz iff for any Q = Qᵀ > 0, there exists unique P = Pᵀ > 0
 *   solving the Lyapunov equation: (A_LC)ᵀ·P + P·(A_LC) = −Q.
 *
 * The quadratic form V(e) = eᵀ·P·e is a Lyapunov function for the error system.
 * ========================================================================= */

/**
 * @brief Solve the continuous-time Lyapunov equation: Aᵀ·P + P·A = −Q.
 *
 * Uses the Bartels-Stewart algorithm (1972) for robust solution.
 * This is the most numerically stable method.
 *
 * @param A  system matrix (n×n)
 * @param Q  right-hand side (n×n), must be symmetric positive definite
 * @param P  output solution (n×n)
 * @param n  dimension
 * @return 0 on success, -1 on failure (A not Hurwitz or numerical issue)
 * Complexity: O(n³)
 */
int lyapunov_solve_ct(const double *A, const double *Q, double *P, int n);

/**
 * @brief Solve the discrete-time Lyapunov equation: Aᵀ·P·A − P = −Q.
 * @return 0 on success, -1 on failure
 */
int lyapunov_solve_dt(const double *A, const double *Q, double *P, int n);

/**
 * @brief Complete Lyapunov analysis of the observer error system.
 *
 * 1. Solves Lyapunov equation for Q = I
 * 2. Computes P's eigenvalues for decay bounds
 * 3. Derives overshoot bound γ = sqrt(λ_max(P)/λ_min(P))
 * 4. Derives decay rate α = λ_min(Q)/(2·λ_max(P))
 *
 * @param A_LC  error dynamics matrix (n×n)
 * @param n     dimension
 * @return      allocated LyapunovAnalysis, or NULL on failure
 */
LyapunovAnalysis* lyapunov_analyze(const double *A_LC, int n);

/**
 * @brief Free a LyapunovAnalysis structure.
 */
void lyapunov_analysis_free(LyapunovAnalysis *la);

/**
 * @brief Verify the Lyapunov inequality numerically:
 * Checks that P > 0 (positive definite) and AᵀP + PA < 0 (negative definite).
 * @return 1 if both hold, 0 otherwise
 */
int lyapunov_verify(const double *A, const double *P, int n, double tol);

/* =========================================================================
 * L5: Error Trajectory Computation
 * ========================================================================= */

/**
 * @brief Simulate the error trajectory ė = (A−LC)·e with initial e₀.
 *
 * Uses matrix exponential for continuous-time:
 *   e(t) = exp((A−LC)·t) · e₀
 *
 * @param A_LC    error dynamics matrix (n×n)
 * @param e0      initial error (n×1)
 * @param n       dimension
 * @param t_start start time
 * @param t_end   end time
 * @param num_pts number of time points to compute
 * @return        allocated ErrorTrajectory, or NULL
 */
ErrorTrajectory* error_trajectory_compute(const double *A_LC,
                                           const double *e0, int n,
                                           double t_start, double t_end,
                                           int num_pts);

/**
 * @brief Simulate discrete-time error trajectory.
 * @return allocated ErrorTrajectory, or NULL
 */
ErrorTrajectory* error_trajectory_discrete(const double *A_LC,
                                            const double *e0, int n,
                                            int num_steps);

/**
 * @brief Free an ErrorTrajectory.
 */
void error_trajectory_free(ErrorTrajectory *et);

/**
 * @brief Compute the convergence rate (exponential decay constant).
 *
 * For continuous-time: e(t) ≈ c·e^{σ·t} where σ = spectral abscissa.
 * For discrete-time:   e[k] ≈ c·ρ^k    where ρ = spectral radius.
 *
 * @param et   error trajectory data
 * @param rate output: estimated exponential rate (log-linear regression)
 * @return R² goodness of fit (0-1), 1 = perfect exponential decay
 */
double error_convergence_rate(const ErrorTrajectory *et, double *rate);

/* =========================================================================
 * L4: Bounding Theorems
 *
 * Theorem (Error Bound, Continuous-Time):
 *   If A−LC is Hurwitz with max Re(λ) = −α < 0, then for any ε > 0,
 *   ||e(t)|| ≤ M·e^{−(α−ε)·t}·||e(0)|| for some M ≥ 1.
 *
 * Theorem (Error Bound, Discrete-Time):
 *   If A−LC is Schur with ρ = max|λ| < 1, then
 *   ||e[k]|| ≤ M·ρ^k·||e[0]|| for some M ≥ 1.
 * ========================================================================= */

/**
 * @brief Compute the overshoot bound M for the error system.
 *
 * Uses the eigenvector condition number: M ≤ κ(V) = ||V||·||V^{-1}||
 * where V is the eigenvector matrix.
 *
 * @param A_LC  error dynamics matrix (n×n)
 * @param n     dimension
 * @return estimated overshoot bound M ≥ 1
 */
double error_overshoot_bound(const double *A_LC, int n);

/**
 * @brief Compute the settling time estimate: time for error to fall below
 * specified percentage of initial value.
 *
 * @param A_LC       error dynamics matrix (n×n)
 * @param n          dimension
 * @param percentage  percentage of initial error (e.g., 5.0 for 5%)
 * @return estimated settling time
 */
double error_settling_time(const double *A_LC, int n, double percentage);

/* =========================================================================
 * L5: Characteristic Polynomial Analysis
 * ========================================================================= */

/**
 * @brief Compute the characteristic polynomial of A_LC:
 * p(λ) = det(λI − A_LC) = λⁿ + a₁·λⁿ⁻¹ + ... + aₙ
 *
 * Uses the Faddeev-LeVerrier algorithm.
 *
 * @param A     input matrix (n×n)
 * @param n     dimension
 * @param coeff output coefficients: coeff[0] = 1, coeff[1] = a₁, ..., coeff[n] = aₙ
 * @return 0 on success
 * Complexity: O(n⁴)
 */
int characteristic_polynomial(const double *A, int n, double *coeff);

/**
 * @brief Evaluate the characteristic polynomial p(λ) at a complex point.
 * @param coeff  polynomial coefficients (n+1 values, coeff[0] = 1)
 * @param n      degree
 * @param re     real part of evaluation point
 * @param im     imaginary part of evaluation point
 * @param out_re output real part
 * @param out_im output imaginary part
 */
void polynomial_eval_complex(const double *coeff, int n,
                              double re, double im,
                              double *out_re, double *out_im);

/* =========================================================================
 * L5: Matrix Exponential for Error Propagation
 * ========================================================================= */

/**
 * @brief Compute the matrix exponential exp(A·t).
 *
 * Uses scaling-and-squaring with Padé approximation (Higham, 2005).
 * This is the most numerically robust method.
 *
 * @param A      input matrix (n×n) — may be modified
 * @param n      dimension
 * @param t      time scaling factor
 * @param result output exp(A·t) (n×n), row-major
 * @return 0 on success, -1 on failure
 * Complexity: O(n³)
 */
int matrix_exponential(double *A, int n, double t, double *result);

/**
 * @brief Compute exp(A·t)·v directly using Krylov subspace methods.
 * More efficient than full expm when only matrix-vector product is needed.
 *
 * @param A      input matrix (n×n), row-major — NOT modified
 * @param v      input vector (n×1)
 * @param n      dimension
 * @param t      time
 * @param result output vector (n×1)
 * @param krylov_dim  Krylov subspace dimension (suggest 30)
 * @return 0 on success
 */
int matrix_expv(const double *A, const double *v, int n, double t,
                 double *result, int krylov_dim);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_ERROR_DYNAMICS_H */
