/**
 * @file separation_principle.h
 * @brief Separation Principle -- independent controller + observer design
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Separation principle definition, certainty equivalence
 *   L2: Controller-observer independence, eigenvalue decoupling
 *   L3: Compensator state-space representation, closed-loop form
 *   L4: Separation theorem proof: eig(A_cl) = eig(A-BK) U eig(A-LC)
 *   L5: Combined compensator synthesis, eigenvalue verification
 *   L6: Observer-based output feedback as canonical problem
 *   L7: Applications: spacecraft GNC, motor control, process industry
 *   L8: Advanced: deterministic separation, stochastic separation,
 *        time-varying separation, nonlinear separation bound
 *
 * Reference: Luenberger, "An introduction to observers" (IEEE TAC, 1971)
 *            Wonham, Linear Multivariable Control: A Geometric Approach (1979)
 *            Anderson & Moore, Optimal Control: Linear Quadratic Methods (1990)
 *            Kwakernaak & Sivan, Linear Optimal Control Systems (1972)
 */

#ifndef MINI_SEP_PRINCIPLE_H
#define MINI_SEP_PRINCIPLE_H

#include "matrix.h"
#include "eigen.h"
#include "pole_placement.h"
#include "observer_design.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L2: Separation Principle Core Definitions
 * ========================================================================= */

/**
 * @brief Observer-based output feedback compensator.
 *
 * COMBINED SYSTEM (L1):
 *   Plant:      x' = A x + B u,    y = C x
 *   Observer:   x_hat' = A x_hat + B u + L (y - C x_hat)
 *   Control:    u = -K x_hat
 *
 * Closed-loop dynamics (2n-dim):
 *   [ x    ]'   [  A       -B K    ] [ x    ]
 *   [ x_hat]  = [  L C   A-BK-L C  ] [ x_hat]
 *
 * SEPARATION THEOREM (L4):
 * Using transformation T = [I 0; I -I]:
 *   T^{-1} A_cl T = [A - B K       B K      ]
 *                   [0          A - L C     ]
 *
 * Therefore: eigenvalues of the 2n closed-loop system are the union of
 * eigenvalues(A - B K) and eigenvalues(A - L C).
 *
 * The controller and observer can be designed INDEPENDENTLY.
 */
typedef struct {
    /* Plant */
    Matrix *A;         /* n x n system matrix */
    Matrix *B;         /* n x m input matrix */
    Matrix *C;         /* p x n output matrix */

    /* Controller (pole placement) */
    Matrix *K;         /* m x n state feedback gain */
    Matrix *A_ctrl;    /* n x n controller dynamics: A - B K */

    /* Observer */
    Matrix *L;         /* n x p observer gain */
    Matrix *A_obs;     /* n x n observer dynamics: A - L C */

    /* Combined 2n-dimensional closed-loop */
    Matrix *A_cl;      /* 2n x 2n combined system matrix */

    /* Compensator transfer function: u(s) = -C_c(s) y(s) */
    Matrix *Ac;        /* n x n compensator dynamics */
    Matrix *Bc;        /* n x p compensator input matrix */
    Matrix *Cc;        /* m x n compensator output matrix */

    int n;             /* plant state dimension */
    int m;             /* input dimension */
    int p;             /* output dimension */
} SeparationCompensator;

/** @brief Allocate and initialize separation compensator structure */
SeparationCompensator *separation_compensator_create(int n, int m, int p);

/** @brief Free separation compensator */
void separation_compensator_free(SeparationCompensator *sc);

/* =========================================================================
 * L4: Separation Theorem — Core Proof
 * ========================================================================= */

/**
 * @brief Verify the separation principle numerically.
 *
 * Computes:
 *   1. Controller eigenvalues: eig(A - B K)
 *   2. Observer eigenvalues:  eig(A - L C)
 *   3. Combined eigenvalues:   eig(A_cl)
 *   4. Verifies: set(3) = set(1) U set(2) within tolerance
 *
 * Theorem (L4): For LTI system with observer-based output feedback,
 * the 2n closed-loop eigenvalues are exactly the union of the n controller
 * eigenvalues and the n observer eigenvalues.
 *
 * @param sc  Configured separation compensator
 * @param tol Tolerance for eigenvalue matching
 * @return    1 if separation principle verified, 0 if not
 */
int separation_principle_verify(const SeparationCompensator *sc, double tol);

/**
 * @brief Construct the 2n-dimensional closed-loop matrix.
 *
 * A_cl = [ A       -B*K      ]
 *        [ L*C     A-B*K-L*C ]
 *
 * Complexity: O(n³)
 */
int separation_build_closed_loop(SeparationCompensator *sc);

/**
 * @brief Apply the separation transformation T to reveal block-triangular form.
 *
 * T = [ I  0 ]
 *     [ I -I ]
 *
 * T^{-1} A_cl T = [ A - B*K    B*K     ]
 *                 [ 0          A - L*C ]
 *
 * This explicitly shows the eigenvalue decoupling.
 */
int separation_apply_transformation(SeparationCompensator *sc);

/* =========================================================================
 * L5: Compensator Synthesis
 * ========================================================================= */

/**
 * @brief Synthesize the complete observer-based compensator.
 *
 * Input: plant (A,B,C), desired controller poles, desired observer poles.
 * Output: fully configured separation compensator with K, L, and A_cl.
 *
 * Algorithm (L5):
 *   1. Compute K via pole placement (Ackermann/Bass-Gura)
 *   2. Compute L via dual pole placement
 *   3. Build combined closed-loop matrix
 *   4. Compute compensator transfer function matrices
 *
 * @param sc          Separation compensator (with A, B, C already set)
 * @param ctrl_poles  Desired controller poles (n elements)
 * @param obs_poles   Desired observer poles (n elements)
 * @return            0 on success
 */
int separation_synthesize(SeparationCompensator *sc,
                           const Complex *ctrl_poles,
                           const Complex *obs_poles);

/**
 * @brief Alternative synthesis: controller poles by LQR, observer by Kalman.
 * This realizes the stochastic separation principle (certainty equivalence).
 */
int separation_synthesize_lqg(SeparationCompensator *sc,
                               const Matrix *Q_ctrl, const Matrix *R_ctrl,
                               const Matrix *Q_obs,  const Matrix *R_obs);

/**
 * @brief Compute compensator state-space realization (Ac, Bc, Cc).
 *
 * Compensator dynamics (L5):
 *   x_hat' = (A - B*K - L*C) x_hat + L y
 *   u      = -K x_hat
 *
 * So: Ac = A - B*K - L*C,  Bc = L,  Cc = -K
 *
 * Transfer function: C_c(s) = Cc (sI - Ac)^{-1} Bc
 */
int separation_compensator_realization(SeparationCompensator *sc);

/* =========================================================================
 * L5: Compensator Analysis
 * ========================================================================= */

/**
 * @brief Compute compensator poles (eigenvalues of Ac).
 */
EigenResult *separation_compensator_poles(const SeparationCompensator *sc);

/**
 * @brief Compute the return ratio at plant input:
 * G(s) = K (sI - A)^{-1} B (loop transfer function)
 */
int separation_return_ratio(const SeparationCompensator *sc,
                             Complex s, Matrix *G_s);

/**
 * @brief Compute stability margins of the combined system.
 * Returns gain and phase margins for SISO systems.
 */
int separation_stability_margins(const SeparationCompensator *sc,
                                  double *gain_margin, double *phase_margin);

/**
 * @brief Simulate the combined closed-loop system response.
 *
 * Initial conditions: x(0), x_hat(0)
 * Input: u(t) = -K x_hat(t)
 *
 * @param sc      Separation compensator
 * @param x0      Initial plant state (n)
 * @param xh0     Initial observer state (n)
 * @param t_span  Total simulation time
 * @param dt      Time step
 * @param n_steps Number of steps
 * @param t_out   Output time vector (n_steps+1)
 * @param x_out   Output plant state trajectory ((n_steps+1) x n)
 * @param xh_out  Output observer state trajectory ((n_steps+1) x n)
 * @param y_out   Output measurement trajectory ((n_steps+1) x p)
 * @param u_out   Output control trajectory ((n_steps+1) x m)
 */
int separation_simulate(const SeparationCompensator *sc,
                         const Vector *x0, const Vector *xh0,
                         double t_span, double dt,
                         Vector *t_out, Matrix *x_out, Matrix *xh_out,
                         Matrix *y_out, Matrix *u_out);

/* =========================================================================
 * L6: Special Cases
 * ========================================================================= */

/**
 * @brief Verify certainty equivalence: controller uses x_hat as if it were x.
 *
 * The certainty equivalence principle (L2): the optimal control law under
 * partial information is obtained by replacing the true state with its
 * optimal estimate in the full-information optimal control law.
 */
int separation_certainty_equivalence_check(const SeparationCompensator *sc);

/**
 * @brief Compute separation error bound.
 *
 * The transient behavior of the combined system depends on how much
 * faster the observer is compared to the controller. This computes
 * an upper bound on the state estimation error during transients.
 */
double separation_transient_error_bound(const SeparationCompensator *sc,
                                         double t);

/**
 * @brief Compare eigenvalue placement strategies:
 *   1. Observer poles 3x faster than controller (practical rule)
 *   2. Observer poles = controller poles (symmetric design)
 *   3. Observer poles slower than controller (bad practice)
 *
 * Returns the convergence time constant for each strategy.
 */
int separation_compare_strategies(const SeparationCompensator *sc,
                                   double *tau_equal, double *tau_3x,
                                   double *tau_slow);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_H */
