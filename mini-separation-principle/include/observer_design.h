/**
 * @file observer_design.h
 * @brief State observer (estimator) design -- Luenberger observer, duality
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Observer definition, estimation error dynamics, observer gain L
 *   L2: Observability concept, dual of controllability, observer convergence
 *   L3: Observability matrix, detectability, observer pole placement
 *   L4: Dual of Wonham theorem: arbitrary observer poles iff observability
 *   L5: Luenberger observer design via Ackermann/Bass-Gura duality
 *   L6: Full-order observer, reduced-order observer canonical problems
 *
 * Reference: Luenberger, "An introduction to observers" (IEEE TAC, 1971)
 *            Luenberger, "Observing the state of a linear system" (IEEE T-MIL, 1964)
 *            Kailath, Linear Systems (1980)
 *            Ogata, Modern Control Engineering (5th Ed, 2010)
 */

#ifndef MINI_SEP_PRINCIPLE_OBSERVER_DESIGN_H
#define MINI_SEP_PRINCIPLE_OBSERVER_DESIGN_H

#include "matrix.h"
#include "eigen.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L2: Observer Definition
 * ========================================================================= */

/**
 * @brief Full-order Luenberger observer for system x' = Ax + Bu, y = Cx.
 *
 * Observer dynamics:
 *   x_hat' = A x_hat + B u + L (y - C x_hat)
 *   = (A - L C) x_hat + B u + L y
 *
 * Definition (L1): The observer is an asymptotic state estimator.
 * The estimation error e = x - x_hat satisfies:
 *   e' = (A - L C) e
 *
 * If (A, C) is observable, the gain L can place eigenvalues of (A - L C)
 * arbitrarily (dual of Wonham theorem).
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    Matrix *L;
    Matrix *A_obs;
    int     n;
    int     m;
    int     p;
} LuenbergerObserver;

LuenbergerObserver *observer_create(int n, int m, int p);
void observer_free(LuenbergerObserver *obs);
int observer_compute_dynamics(LuenbergerObserver *obs);
int observer_is_stable(const LuenbergerObserver *obs, double tol);
double observer_convergence_rate(const LuenbergerObserver *obs);

/* =========================================================================
 * L2: Observability Tests
 * ========================================================================= */

int observability_matrix(const Matrix *A, const Matrix *C, Matrix *O);
int is_observable(const Matrix *A, const Matrix *C, double tol);
int is_detectable(const Matrix *A, const Matrix *C, double tol);

/* =========================================================================
 * L5: Observer Gain Design -- Duality Approach
 * ========================================================================= */

/**
 * @brief Design observer gain via duality with pole placement.
 *
 * DUALITY PRINCIPLE (L4): Designing L for (A, C) to place poles of A - L C
 * is equivalent to designing K for (A^T, C^T) to place poles of A^T - C^T K.
 * Then L = K^T.
 */
int observer_dual_ackermann(const Matrix *A, const Matrix *C,
                             const Complex *obs_poles, Matrix *L);

int observer_fast_design(const Matrix *A, const Matrix *C,
                          double rate, double damping, Matrix *L);

/* =========================================================================
 * L5: Optimal Observer Design
 * ========================================================================= */

/**
 * @brief Design optimal observer gain (steady-state Kalman filter).
 *
 * For system with process noise w ~ N(0,Q) and measurement noise v ~ N(0,R):
 * Steady-state Kalman gain: L = P C^T R^{-1}
 * where P solves the filter algebraic Riccati equation (FARE):
 *   A P + P A^T - P C^T R^{-1} C P + Q = 0
 */
int observer_kalman_gain(const Matrix *A, const Matrix *C,
                          const Matrix *Q, const Matrix *R, Matrix *L);

int observer_robust_design(const Matrix *A, const Matrix *C,
                            double alpha, Matrix *L);

/* =========================================================================
 * L6: Reduced-Order Observer
 * ========================================================================= */

/**
 * @brief Reduced-order observer (Luenberger, 1971).
 *
 * When some states are directly measured, the observer only needs to
 * estimate the unmeasured states. Observer order is n-p instead of n.
 */
typedef struct {
    Matrix *F;
    Matrix *G;
    Matrix *H;
    Matrix *P;
    Matrix *V;
    int     n;
    int     p;
    int     n_red;
} ReducedOrderObserver;

ReducedOrderObserver *reduced_observer_create(int n, int p, int m);
void reduced_observer_free(ReducedOrderObserver *rob);

int reduced_observer_design(const Matrix *A, const Matrix *B, const Matrix *C,
                             const Complex *obs_poles, ReducedOrderObserver *rob);

int reduced_observer_estimate(const ReducedOrderObserver *rob,
                               const Vector *z, const Vector *y, Vector *x_hat);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_OBSERVER_DESIGN_H */
