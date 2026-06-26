/**
 * @file observer_gain_design.h
 * @brief Luenberger Observer Gain Design — Pole Placement and Synthesis Algorithms
 * @module mini-luenberger-observer
 *
 * The observer gain L must be chosen so that the error dynamics
 * ė = (A−LC)·e are asymptotically stable. This is achieved by placing
 * the eigenvalues of A−LC at desired locations.
 *
 * Duality Principle (Luenberger, 1964):
 *   Designing L for (A, C) is equivalent to designing K for (Aᵀ, Cᵀ)
 *   as a state feedback gain. That is, L = dual_pole_place(Aᵀ, Cᵀ, poles).
 *
 * Design Methods Covered:
 *   Method 0: Direct Pole Placement — solve (A−LC) = A_desired for L
 *   Method 1: Duality-Based — L = Kᵀ where K is state feedback gain for (Aᵀ, Cᵀ)
 *   Method 2: Ackermann Formula for Observers — L = φ(A)·O⁻¹·[0;...;0;1]
 *   Method 3: Bass-Gura Formula — transforms to observable canonical form
 *   Method 4: Lyapunov Equation — solves for L using Lyapunov stability
 *
 * Knowledge coverage:
 *   L1: Observer gain L definition, design configuration
 *   L2: Duality concept — observer design mirrors state feedback
 *   L3: Controllability/observability canonical forms, matrix similarity
 *   L4: Pole placement theorem (Wonham, 1967): arbitrary pole placement ⇔ observability
 *   L5: Ackermann, Bass-Gura, duality-based algorithms, QR-based design
 *   L7: Application-specific gain tuning (aerospace, automotive)
 *
 * References:
 *   Luenberger (1964) — Duality principle for observers
 *   Ackermann, "Abtastregelung" (1972) — Ackermann formula for observer
 *   Bass & Gura (1965) — Canonical form design
 *   Wonham, "On Pole Assignment in Multi-input Controllable Linear Systems" (1967)
 *   Kailath (1980) Ch.3 — Observer design
 *   Ogata (2010) Ch.12 — Pole placement for observers
 */

#ifndef OBSERVER_GAIN_DESIGN_H
#define OBSERVER_GAIN_DESIGN_H

#include "luenberger_observer.h"
#include "observer_error_dynamics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Design Configuration (shared with luenberger_observer.h via ObserverConfig)
 * ========================================================================= */

/* Forward declarations for design methods enumeration */

/** Observer design method identifiers */
typedef enum {
    OBS_DESIGN_DIRECT_POLE  = 0,  /**< Direct pole placement */
    OBS_DESIGN_DUALITY      = 1,  /**< Duality-based (Kᵀ for Aᵀ, Cᵀ) */
    OBS_DESIGN_ACKERMANN    = 2,  /**< Ackermann formula for observers */
    OBS_DESIGN_BASS_GURA    = 3,  /**< Bass-Gura canonical form method */
    OBS_DESIGN_LYAPUNOV     = 4,  /**< Lyapunov equation based design */
    OBS_DESIGN_EIGEN_STRUCT = 5   /**< Eigenstructure assignment */
} ObserverDesignMethod;

/**
 * @brief Extended design result with diagnostics.
 */
typedef struct {
    double *L;              /**< Computed observer gain (n×p), row-major */
    double *A_LC;           /**< Resulting error dynamics A−LC (n×n), row-major */
    double *eig_re;         /**< Achieved closed-loop eigenvalue real parts (n) */
    double *eig_im;         /**< Achieved closed-loop eigenvalue imag parts (n) */
    int     n;              /**< System order */
    int     p;              /**< Output count */
    int     converged;      /**< 1 if design succeeded, 0 if failed */
    int     iterations;     /**< Number of iterations used */
    double  pole_error_max; /**< max_i |λ_desired,i − λ_achieved,i| */
    double  gain_norm_fro;  /**< Frobenius norm of L */
    double  gain_norm_2;    /**< Spectral norm of L */
    double  condition;      /**< Condition number of design problem */
    int     is_stable;      /**< 1 if A−LC is Hurwitz */
    double  spectral_abscissa; /**< max(Re(λ(A−LC))) */
} ObserverDesignResult;

/**
 * @brief Create and initialize an ObserverDesignResult.
 */
ObserverDesignResult* design_result_create(int n, int p);
void design_result_free(ObserverDesignResult *res);
void design_result_print(const ObserverDesignResult *res);

/* =========================================================================
 * L5: Main Design Dispatch
 * ========================================================================= */

/**
 * @brief Design observer gain L using the specified method.
 *
 * This is the main synthesis function. It dispatches to the appropriate
 * sub-algorithm based on config->design_method.
 *
 * @param A        system matrix (n×n), row-major
 * @param C        output matrix (p×n), row-major
 * @param n        state dimension
 * @param p        output dimension
 * @param config   design configuration (desired poles, method, parameters)
 * @param L_out    output: computed observer gain (n×p), row-major
 * @return allocated ObserverDesignResult with full diagnostics, or NULL on failure
 *
 * Algorithm selection:
 *   DIRECT_POLE — good for low-order systems (n≤4), direct linear solve
 *   DUALITY     — leverages existing state feedback code, most versatile
 *   ACKERMANN   — simple formula, good for SISO, numerically less stable for large n
 *   BASS_GURA   — uses canonical forms, educational value, stable for n≤10
 *   LYAPUNOV    — computes L from Lyapunov equation, good for guaranteed stability
 *   EIG_STRUCT  — assigns both eigenvalues AND eigenvectors, most flexible
 */
ObserverDesignResult* observer_gain_design(
    const double *A, const double *C, int n, int p,
    const ObserverConfig *config,
    double *L_out);

/* =========================================================================
 * L5: Method 0 — Direct Pole Placement
 *
 * Solves the linear matrix equation directly for L:
 *   For each desired eigenvalue λ_i with eigenvector v_i:
 *     (A − LC)v_i = λ_i v_i  ⇒  LC v_i = (A − λ_i I) v_i
 *   This yields a system of equations for the entries of L.
 *
 * Most accurate for small systems (n ≤ 4).
 * ========================================================================= */

/**
 * @brief Direct pole placement for observer gain.
 *
 * Sets up and solves the linear system L·(C·V) = A·V − V·Λ where
 * V is the matrix of desired eigenvectors.
 *
 * @param A           system matrix (n×n)
 * @param C           output matrix (p×n)
 * @param n           state dimension
 * @param p           output dimension
 * @param poles_r     desired pole real parts (n values)
 * @param poles_i     desired pole imaginary parts (n values)
 * @param L_out       output gain (n×p)
 * @return 0 on success, -1 on singular/infeasible placement
 * Complexity: O(n³ + n²p)
 */
int direct_pole_place_observer(const double *A, const double *C,
                                int n, int p,
                                const double *poles_r, const double *poles_i,
                                double *L_out);

/* =========================================================================
 * L5: Method 1 — Duality-Based Design
 *
 * Theorem (Duality): The pair (A, C) is observable iff (Aᵀ, Cᵀ) is controllable.
 * Therefore, observer pole placement for (A, C) is equivalent to
 * state feedback pole placement for (Aᵀ, Cᵀ).
 *
 * Algorithm:
 *   1. Form dual system: A_dual = Aᵀ, B_dual = Cᵀ
 *   2. Design state feedback K for (A_dual, B_dual) with desired poles
 *   3. Observer gain: L = Kᵀ
 * ========================================================================= */

/**
 * @brief Design observer gain via duality.
 *
 * @param A       system matrix (n×n)
 * @param C       output matrix (p×n)
 * @param n       state dimension
 * @param p       output dimension
 * @param poles_r desired pole real parts (n values)
 * @param poles_i desired pole imaginary parts (n values)
 * @param L_out   output gain (n×p)
 * @return 0 on success, -1 if (Aᵀ, Cᵀ) is uncontrollable
 * Complexity: O(n³)
 */
int duality_pole_place_observer(const double *A, const double *C,
                                 int n, int p,
                                 const double *poles_r, const double *poles_i,
                                 double *L_out);

/**
 * @brief State feedback pole placement for a controllable pair (A, B).
 * Used internally by the duality method.
 *
 * Places eigenvalues of A − B·K at desired locations.
 * Uses the controllable canonical form (phase-variable) approach.
 *
 * Reference: Kailath (1980), Chen (1999)
 *
 * @param A       system matrix (n×n) — MODIFIED for working copy
 * @param B       input matrix (n×m) — single-column for SISO
 * @param n       state dimension
 * @param m       input dimension (must be 1 for this implementation)
 * @param poles_r desired pole real parts
 * @param poles_i desired pole imaginary parts
 * @param K       output state feedback gain (m×n)
 * @return 0 on success
 */
int state_feedback_pole_place(double *A, const double *B, int n, int m,
                               const double *poles_r, const double *poles_i,
                               double *K);

/* =========================================================================
 * L5: Method 2 — Ackermann Formula for Observers
 *
 * Theorem (Ackermann, 1972, adapted for observers):
 *   For a SISO observable system (A, C), the observer gain that places
 *   the eigenvalues of A−LC at λ₁,...,λₙ is:
 *
 *     L = φ(A) · O⁻¹ · [0, 0, ..., 0, 1]ᵀ
 *
 *   where φ(λ) = (λ−λ₁)(λ−λ₂)...(λ−λₙ) is the desired characteristic
 *   polynomial, and O is the observability matrix.
 *
 * Note: This formulation is efficient but numerically sensitive for n > 10.
 * For multi-output systems, generalize to dual of MIMO Ackermann.
 * ========================================================================= */

/**
 * @brief Compute observer gain via Ackermann formula.
 *
 * @param A       system matrix (n×n)
 * @param C       output matrix (p×n) — single output row for this implementation
 * @param n       state dimension
 * @param p       output dimension (must be 1 for this direct implementation)
 * @param poles_r desired pole real parts
 * @param poles_i desired pole imaginary parts
 * @param L_out   output gain (n×1 for SISO)
 * @return 0 on success, -1 if system is unobservable
 * Complexity: O(n³)
 */
int ackermann_observer_gain(const double *A, const double *C,
                             int n, int p,
                             const double *poles_r, const double *poles_i,
                             double *L_out);

/* =========================================================================
 * L5: Method 3 — Bass-Gura Formula for Observers
 *
 * Algorithm:
 *   1. Compute observability matrix O and its inverse
 *   2. Compute coefficients of desired characteristic polynomial
 *   3. Compute coefficients of original characteristic polynomial
 *   4. Observer gain: L = (a − α) · T⁻¹ where T transforms to
 *      observable canonical form
 *
 * The Bass-Gura formula is the dual of the controllable canonical form
 * approach for state feedback.
 * ========================================================================= */

/**
 * @brief Compute observer gain via Bass-Gura formula.
 *
 * @param A       system matrix (n×n)
 * @param C       output matrix (p×n) — single output for SISO
 * @param n       state dimension
 * @param p       output dimension
 * @param poles_r desired pole real parts
 * @param poles_i desired pole imaginary parts
 * @param L_out   output gain (n×p)
 * @return 0 on success, -1 if unobservable
 * Complexity: O(n³)
 */
int bass_gura_observer_gain(const double *A, const double *C,
                             int n, int p,
                             const double *poles_r, const double *poles_i,
                             double *L_out);

/**
 * @brief Compute the observability matrix O = [C; CA; CA²; ...; CAⁿ⁻¹].
 *
 * @param A   system matrix (n×n)
 * @param C   output matrix (p×n)
 * @param n   state dimension
 * @param p   output dimension
 * @param O   output: observability matrix (pn×n), row-major
 *             O[0:p][:] = C, O[p:2p][:] = C·A, etc.
 * @return rank of observability matrix (n if fully observable)
 * Complexity: O(p·n³)
 */
int observability_matrix(const double *A, const double *C, int n, int p, double *O);

/**
 * @brief Compute the rank of the observability matrix via SVD.
 * @return numerical rank (number of singular values > tol)
 */
int observability_rank(const double *A, const double *C, int n, int p, double tol);

/**
 * @brief Check if (A, C) is observable.
 * @return 1 if observable (rank(O) = n), 0 otherwise
 */
int is_observable(const double *A, const double *C, int n, int p, double tol);

/* =========================================================================
 * L5: Method 4 — Lyapunov-Based Observer Design
 *
 * Instead of placing eigenvalues exactly, this method finds L such that
 * the Lyapunov equation (A−LC)ᵀ·P + P·(A−LC) = −Q has a solution P > 0
 * for given Q > 0. This guarantees stability without explicit pole placement.
 *
 * We parameterize the search over L and solve:
 *   (A−LC)ᵀ·P + P·(A−LC) = −I   ⇒   find L, P > 0
 *
 * This is a Linear Matrix Inequality (LMI) feasibility problem.
 * ========================================================================= */

/**
 * @brief Design observer gain via Lyapunov feasibility.
 *
 * Uses a gradient descent method to find L that solves the Lyapunov equation
 * with P > 0 for Q = I.
 *
 * @param A       system matrix (n×n)
 * @param C       output matrix (p×n)
 * @param n       state dimension
 * @param p       output dimension
 * @param L_out   output gain (n×p)
 * @param max_iter maximum gradient descent iterations
 * @param step    step size for gradient descent
 * @return 0 on success, -1 if no feasible L found within max_iter
 * Complexity: O(n³) per iteration
 */
int lyapunov_observer_gain(const double *A, const double *C,
                            int n, int p,
                            double *L_out, int max_iter, double step);

/* =========================================================================
 * L5: SISO Pole Placement Utilities
 *
 * These are helper functions that compute the transformation to
 * observable canonical form, and place poles in that form.
 * ========================================================================= */

/**
 * @brief Compute the desired characteristic polynomial from pole locations.
 *
 * Given poles λ₁,...,λₙ (possibly complex, in conjugate pairs),
 * compute the coefficients of:
 *   p(λ) = (λ−λ₁)(λ−λ₂)...(λ−λₙ) = λⁿ + a₁·λⁿ⁻¹ + ... + aₙ
 *
 * @param poles_r  real parts of desired poles (n values)
 * @param poles_i  imaginary parts of desired poles (n values)
 * @param n        number of poles
 * @param coeff    output: coefficients a₁,...,aₙ (n values, coeff[0]=a₁)
 *                 Caller must allocate n+1 doubles; coeff[0]=1 is implicit
 * Complexity: O(n²)
 */
void desired_polynomial(const double *poles_r, const double *poles_i,
                         int n, double *coeff);

/**
 * @brief Transform a SISO system to observable canonical form.
 *
 * Observable canonical form:
 *   A_obs = T·A·T⁻¹,  C_obs = C·T⁻¹ = [0, 0, ..., 0, 1]
 *
 * @param A     system matrix (n×n) — modified in place
 * @param C     output row (1×n) — modified in place
 * @param n     dimension
 * @param T     output: transformation matrix (n×n)
 * @param Tinv  output: inverse transformation (n×n)
 * @return 0 on success, -1 if unobservable
 * Complexity: O(n³)
 */
int observable_canonical_form(double *A, double *C, int n,
                               double *T, double *Tinv);

/* =========================================================================
 * L5: Gain Norm Analysis
 * ========================================================================= */

/**
 * @brief Compute Frobenius norm of observer gain ||L||_F.
 */
double observer_gain_frobenius(const double *L, int n, int p);

/**
 * @brief Compute spectral norm (2-norm) of observer gain ||L||₂.
 * Uses power iteration for the largest singular value.
 */
double observer_gain_spectral(const double *L, int n, int p, int max_iter);

/**
 * @brief Verify that the designed gain achieves the desired poles.
 * Compares eigenvalues of (A−LC) against requested poles.
 * @return maximum absolute error between desired and achieved poles
 */
double verify_pole_placement(const double *A, const double *C,
                              const double *L, int n, int p,
                              const double *poles_r, const double *poles_i);

/* =========================================================================
 * L5: Discrete-Time Observer Gain Design
 * ========================================================================= */

/**
 * @brief Design observer gain for discrete-time systems.
 *
 * Places eigenvalues of A−LC inside the unit circle.
 * Maps continuous-time pole locations s to discrete-time z = e^{s·dt}.
 *
 * @param A       discrete system matrix (n×n)
 * @param C       output matrix (p×n)
 * @param n       state dimension
 * @param p       output dimension
 * @param dt      sample time
 * @param poles_continuous_r  desired continuous-time pole real parts
 * @param poles_continuous_i  desired continuous-time pole imaginary parts
 * @param L_out   output discrete observer gain (n×p)
 * @return 0 on success
 */
int discrete_observer_gain_design(const double *A, const double *C,
                                   int n, int p, double dt,
                                   const double *poles_continuous_r,
                                   const double *poles_continuous_i,
                                   double *L_out);

/* =========================================================================
 * L5: Multi-Output (MIMO) Observer Design
 * ========================================================================= */

/**
 * @brief Design observer gain for multi-output systems using
 * the recursive dual of the MIMO state feedback algorithm.
 *
 * @param A       system matrix (n×n)
 * @param C       output matrix (p×n), p > 1
 * @param n       state dimension
 * @param p       output dimension
 * @param poles_r desired pole real parts (n values)
 * @param poles_i desired pole imaginary parts (n values)
 * @param L_out   output gain (n×p)
 * @return 0 on success
 * Complexity: O(p·n³)
 */
int mimo_observer_gain_design(const double *A, const double *C,
                               int n, int p,
                               const double *poles_r, const double *poles_i,
                               double *L_out);

/* =========================================================================
 * L5: Robustness Analysis
 * ========================================================================= */

/**
 * @brief Compute the gain margin of the observer error dynamics.
 * How much can the gain L be perturbed before instability?
 *
 * @param A_LC  nominal error dynamics (n×n)
 * @param n     dimension
 * @param gm_low  output: lower gain margin (factor < 1)
 * @param gm_high output: upper gain margin (factor > 1)
 * Complexity: O(n³) via eigenvalue search
 */
void observer_gain_margin(const double *A_LC, int n,
                           double *gm_low, double *gm_high);

/**
 * @brief Compute sensitivity of eigenvalues to perturbations in L.
 * Uses eigenvalue condition numbers.
 *
 * @param A_LC  error dynamics (n×n)
 * @param n     dimension
 * @param sens  output: eigenvalue sensitivities (n values)
 * Complexity: O(n³)
 */
void eigenvalue_sensitivity(const double *A_LC, int n, double *sens);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_GAIN_DESIGN_H */
