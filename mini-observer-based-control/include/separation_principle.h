/**
 * @file separation_principle.h
 * @brief Separation Principle — Formal statement, proof structure, and verification
 * @module mini-observer-based-control
 *
 * The Separation Principle (also called the "Separation Theorem" or
 * "Certainty Equivalence Principle") is the foundational result that
 * justifies observer-based control design. It states that the design
 * of state feedback and observer can be done independently.
 *
 * Knowledge coverage:
 *   L1: Separation principle definition, closed-loop eigenvalue decoupling
 *   L2: Certainty equivalence concept, estimation-control separation
 *   L3: Block triangular structure of [x; e] dynamics
 *   L4: Theorem statement and constructive proof via similarity transform
 *   L5: Numerical verification of eigenvalue decoupling
 *   L6: Application to canonical observer-based control problems
 *
 * Theorem (Separation Principle, Luenberger 1964):
 *   For the LTI system:
 *     dx/dt = A x + B u
 *     y = C x
 *   with observer-based controller:
 *     dx̂/dt = A x̂ + B u + L (y - C x̂)
 *     u = -K x̂
 *   The closed-loop system in coordinates [x; e] (where e = x - x̂) is:
 *     d/dt [x] = [A-BK    BK  ] [x]
 *     d/dt [e]   [ 0     A-LC ] [e]
 *   Therefore the closed-loop eigenvalues are:
 *     eig(A_cl) = eig(A - BK) ∪ eig(A - LC)
 *
 * References:
 *   Luenberger, D.G., "Observing the State of a Linear System" (IEEE, 1964)
 *   Luenberger, D.G., "An Introduction to Observers" (IEEE TAC, 1971)
 *   Astrom & Wittenmark, "Computer-Controlled Systems" (1997) Ch. 10
 *   Zhou, Doyle & Glover, "Robust and Optimal Control" (1996) Ch. 14
 *   MIT 6.241 / Stanford ENGR207B / Caltech CDS 110
 */

#ifndef SEPARATION_PRINCIPLE_H
#define SEPARATION_PRINCIPLE_H

#include "observer_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Separation Analysis Data Types
 * ========================================================================= */

/**
 * @brief Results of separation principle verification.
 *
 * Contains the eigenvalues of the three relevant matrices
 * and quantitative verification metrics.
 */
typedef struct {
    int     n;               /**< System order */
    double *cl_eig_re;       /**< Closed-loop eig real parts (using observer) */
    double *cl_eig_im;       /**< Closed-loop eig imaginary parts */
    double *fb_eig_re;       /**< State feedback eig real parts (A-BK) */
    double *fb_eig_im;       /**< State feedback eig imaginary parts */
    double *ob_eig_re;       /**< Observer eig real parts (A-LC) */
    double *ob_eig_im;       /**< Observer eig imaginary parts */
    double  separation_error;/**< Max eigenvalue matching error (should be ~0) */
    int     separation_holds;/**< 1 if separation is verified */
} SeparationResult;

/**
 * @brief Closed-loop matrix in error coordinates.
 *
 * A_err = [ A - B*K     B*K    ]
 *         [    0       A - L*C ]
 *
 * This is block upper-triangular, proving eigenvalue decoupling.
 */
typedef struct {
    double *A11;  /**< (A - BK) block, n×n */
    double *A12;  /**< BK block, n×n */
    double *A22;  /**< (A - LC) block, n×n */
    int     n;    /**< System order */
} ErrorCoordinateSystem;

/* =========================================================================
 * L4: Separation Principle — Formal Verification
 * ========================================================================= */

/**
 * @brief Build the error-coordinate closed-loop system.
 *
 * Transforms the augmented state [x; x̂] to [x; e] where e = x - x̂.
 * In these coordinates, the dynamics matrix becomes block triangular,
 * revealing the separation structure.
 *
 * This is a constructive proof of the separation principle (L4).
 *
 * @param obc  Fully designed observer-based controller
 * @param sys  Output error-coordinate system (allocated by caller)
 * @return     0 on success
 */
int sp_build_error_system(const ObserverBasedController *obc,
                           ErrorCoordinateSystem *sys);

/**
 * @brief Verify the separation principle numerically.
 *
 * Computes eigenvalues of (A-BK), (A-LC), and the closed-loop system,
 * then checks that:
 *   eig(A_cl) ≈ eig(A-BK) ∪ eig(A-LC)
 *
 * Returns a SeparationResult with detailed analysis.
 *
 * @param obc  Fully designed controller
 * @return     SeparationResult (caller must free via sp_free_result)
 */
SeparationResult* sp_verify(const ObserverBasedController *obc);

/**
 * @brief Free a SeparationResult.
 */
void sp_free_result(SeparationResult *result);

/* =========================================================================
 * L2: Certainty Equivalence Principle
 * ========================================================================= */

/**
 * @brief Check if the certainty equivalence property holds.
 *
 * Certainty Equivalence: The control law computed using the state estimate
 * is the same as the optimal control law that would be computed if the
 * true state were known.
 *
 * In LQG control, this is always true (L2 concept).
 * We verify: K*x̂ vs K*x produce same control structure.
 *
 * @param obc   Controller
 * @param x     True state
 * @param x_hat Estimated state
 * @param tol   Tolerance
 * @return      1 if the controller satisfies certainty equivalence structure
 */
int sp_check_certainty_equivalence(const ObserverBasedController *obc,
                                    const double *x, const double *x_hat,
                                    double tol);

/* =========================================================================
 * L4/L5: Eigenvalue Analysis of Controller Components
 * ========================================================================= */

/**
 * @brief Compute eigenvalues of the state feedback closed-loop (A - B K).
 *
 * These are the "ideal" closed-loop poles assuming full state feedback.
 *
 * @param obc     Controller with K set
 * @param eig_re  Output real parts (n values)
 * @param eig_im  Output imaginary parts (n values)
 * @return        0 on success
 */
int sp_state_feedback_eigenvalues(const ObserverBasedController *obc,
                                   double *eig_re, double *eig_im);

/**
 * @brief Compute eigenvalues of the observer error dynamics (A - L C).
 *
 * These are the observer poles determining estimation convergence rate.
 *
 * @param obc     Controller with L set
 * @param eig_re  Output real parts (n values)
 * @param eig_im  Output imaginary parts (n values)
 * @return        0 on success
 */
int sp_observer_eigenvalues(const ObserverBasedController *obc,
                             double *eig_re, double *eig_im);

/**
 * @brief Compute the combined closed-loop eigenvalues in [x; x̂] coordinates.
 *
 * The 2n eigenvalues should equal the union of state-feedback and observer
 * eigenvalues if the separation principle holds.
 *
 * @param obc     Controller
 * @param eig_re  Output real parts (2n values)
 * @param eig_im  Output imaginary parts (2n values)
 * @return        0 on success
 */
int sp_combined_eigenvalues(const ObserverBasedController *obc,
                             double *eig_re, double *eig_im);

/* =========================================================================
 * L5: Separation Margin and Robustness
 * ========================================================================= */

/**
 * @brief Compute the separation margin — the minimum distance between
 *        any state-feedback eigenvalue and any observer eigenvalue.
 *
 * A larger separation margin indicates that the observer dynamics are
 * sufficiently faster than the closed-loop dynamics, preventing
 * adverse interaction.
 *
 * This relates to the "rule of thumb" that observer poles should be
 * 3-10 times faster than closed-loop poles (L5 engineering heuristic).
 *
 * @param obc  Controller
 * @return     Minimum distance between FB and OB eigenvalue sets
 */
double sp_separation_margin(const ObserverBasedController *obc);

/**
 * @brief Compute the condition number of the closed-loop eigenvector matrix.
 *
 * High condition number indicates sensitivity to parameter variations.
 *
 * @param obc  Controller
 * @return     Condition number estimate (infinity norm based)
 */
double sp_closed_loop_condition(const ObserverBasedController *obc);

/* =========================================================================
 * L4: Stability Guarantee Theorem
 * ========================================================================= */

/**
 * @brief Verify that observer-based control preserves closed-loop stability.
 *
 * Theorem (L4): If (A-BK) is Hurwitz and (A-LC) is Hurwitz, then
 * the observer-based closed-loop system is Hurwitz.
 *
 * This is a direct consequence of the separation principle: the
 * closed-loop eigenvalues are the union of the two stable sets.
 *
 * @param obc  Controller
 * @return     1 if closed-loop is guaranteed stable
 */
int sp_stability_guarantee(const ObserverBasedController *obc);

/**
 * @brief Print a formatted separation analysis report.
 */
void sp_print_report(const SeparationResult *result);

/**
 * @brief Print the error-coordinate system blocks.
 */
void sp_print_error_system(const ErrorCoordinateSystem *sys);

#ifdef __cplusplus
}
#endif

#endif /* SEPARATION_PRINCIPLE_H */