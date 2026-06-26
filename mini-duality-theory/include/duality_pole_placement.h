#ifndef DUALITY_POLE_PLACEMENT_H
#define DUALITY_POLE_PLACEMENT_H

/**
 * @file duality_pole_placement.h
 * @brief Pole Placement ↔ Observer Design Duality
 *
 * The dual relationship between state feedback pole placement and
 * observer gain design is:
 *
 *   Given: K = place(A, B, p)  (state feedback gain)
 *   Then:  L = place(A^T, C^T, p)^T  (observer gain for dual poles)
 *
 * This means an observer for Σ = (A,B,C) with poles at p can be designed
 * by computing the state feedback gain for Σ_d = (A^T, C^T, B^T) and
 * transposing the result: L = K_dual^T.
 *
 * Knowledge points:
 *   L1: Pole specification, feedback/observer gain structs
 *   L2: Duality of pole placement problems
 *   L4: Ackermann formula duality
 *   L5: Bass-Gura formula duality
 *   L5: Duality-based observer design algorithm
 *   L8: Eigenvalue sensitivity under duality
 *
 * References:
 *   Ackermann (1972), "Der Entwurf linearer Regelungssysteme"
 *   Kailath (1980), "Linear Systems", Section 5.2
 *   Luenberger (1971), "An Introduction to Observers"
 */

#include "duality_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: Pole Specification
   ==================================================================== */

/**
 * @brief Desired closed-loop pole locations.
 *
 * Poles can be real or complex conjugate pairs. For duality,
 * the same pole set is used for both controller and observer.
 */
typedef struct {
    double *real_part;   /**< Real parts of desired poles      */
    double *imag_part;   /**< Imag parts of desired poles      */
    int     n;           /**< Number of poles (= state dim)    */
    double  dominant_pole; /**< Rightmost real part (slowest)  */
    double  damping_min;   /**< Minimum damping ratio          */
    double  bandwidth;     /**< Approximate closed-loop bandwidth */
} pole_spec_t;

/* ====================================================================
   L2: Pole Placement Result (Controller Side)
   ==================================================================== */

/**
 * @brief State feedback pole placement result.
 *
 * For primal Σ = (A,B): find K such that σ(A - B K) = desired_poles
 */
typedef struct {
    double *K;           /**< State feedback gain, m x n       */
    double *A_cl;        /**< Closed-loop matrix A - B*K       */
    double *actual_poles_real; /**< Actual closed-loop poles (real)  */
    double *actual_poles_imag; /**< Actual closed-loop poles (imag)  */
    int     n, m;
    bool    success;
    double  max_pole_error;   /**< max |desired - actual|       */
} pole_placement_result_t;

/* ====================================================================
   L2: Observer Gain Result (Dual Side)
   ==================================================================== */

/**
 * @brief Observer gain design result.
 *
 * For primal Σ = (A,C): find L such that σ(A - L C) = desired_poles
 *
 * By duality: L = place_poles(A^T, C^T, poles)^T
 */
typedef struct {
    double *L;           /**< Observer gain, n x p             */
    double *A_obs;       /**< Observer matrix A - L*C          */
    double *actual_poles_real; /**< Actual observer poles (real) */
    double *actual_poles_imag; /**< Actual observer poles (imag) */
    int     n, p;
    bool    success;
    double  max_pole_error;
} observer_gain_result_t;

/* ====================================================================
   L2: Dual Pole Placement — The Key Data Structure
   ==================================================================== */

/**
 * @brief Dual pole placement: controller + observer from same poles.
 *
 * Computes K = place(A, B, poles) and L = place(A^T, C^T, poles)^T
 * and verifies duality: L should equal K_dual^T where K_dual is
 * the feedback gain for the dual system.
 */
typedef struct {
    pole_placement_result_t  controller;     /**< State feedback result    */
    observer_gain_result_t   observer;       /**< Observer design result   */
    pole_spec_t              poles;          /**< Target pole set (shared) */

    /* Dual verification: if we design observer via dual system */
    double *L_by_duality;    /**< L = place(A^T, C^T, poles)^T */
    double  duality_gap;     /**< ||L - L_by_duality||_F       */
    bool    duality_verified;

    int     n, m, p;
} dual_pole_placement_t;

/* ====================================================================
   L4: Ackermann Formula for Pole Placement
   ==================================================================== */

/**
 * @brief Ackermann's formula for SISO pole placement.
 *
 * K = e_n^T * C^{-1} * p(A)
 *
 * where C is the controllability matrix, p(A) is the characteristic
 * polynomial of the desired closed-loop system evaluated at A,
 * and e_n = [0, ..., 0, 1].
 *
 * Duality: The observer gain L for the dual system can be computed
 * by applying Ackermann's formula to (A^T, C^T).
 */
typedef struct {
    double *characteristic_poly; /**< Desired char poly coeffs, a_0..a_{n-1} */
    double *p_A;                 /**< p(A) = A^n + a_{n-1}A^{n-1} + ... + a_0 I */
    double *K_ackermann;         /**< Feedback gain by Ackermann formula       */
    int     n;
    bool    computed;
} ackermann_result_t;

/* ====================================================================
   L5: Bass-Gura Formula
   ==================================================================== */

/**
 * @brief Bass-Gura pole placement formula.
 *
 * K = (α - a) * T_contr^{-1}
 *
 * where α = desired characteristic poly coeffs,
 *       a = original characteristic poly coeffs,
 *       T_contr = controllability matrix in controllable canonical form.
 *
 * This is an alternative to Ackermann that works via the
 * controllable canonical transformation.
 */
typedef struct {
    double *coeff_original;  /**< Original char poly coeffs    */
    double *coeff_desired;   /**< Desired char poly coeffs     */
    double *T_contr;         /**< Controllability canonical transform */
    double *T_contr_inv;     /**< Inverse transform            */
    double *K_bass_gura;     /**< Feedback gain by Bass-Gura   */
    int     n;
    bool    computed;
} bass_gura_result_t;

/* ====================================================================
   L5: Duality-Based Observer Design
   ==================================================================== */

/**
 * @brief Design an observer by leveraging the duality principle.
 *
 * Algorithm:
 *   1. Form dual system Σ_d = (A^T, C^T, B^T)
 *   2. Compute state feedback K_dual = place(Σ_d, poles)
 *   3. Observer gain L = K_dual^T
 *
 * This is the most elegant application of duality in control design.
 */
typedef struct {
    ss_system_t  dual_system;     /**< Σ_d = (A^T, C^T, B^T)       */
    pole_placement_result_t  feedback_on_dual; /**< K for Σ_d      */
    double  *L_observer;          /**< Final observer gain = K_dual^T */
    double  *A_observer;          /**< A - L*C matrix               */
    double  *eigenvalues_real;    /**< Observer eigenvalues (real)  */
    double  *eigenvalues_imag;    /**< Observer eigenvalues (imag)  */
    int     n, p;
    bool    success;
    double  design_time_ms;       /**< Timing for performance       */
} duality_based_observer_t;

/* ====================================================================
   Memory Management
   ==================================================================== */

pole_spec_t              pole_spec_alloc(int n);
void                     pole_spec_free(pole_spec_t *ps);
int                      pole_spec_from_damping_bandwidth(int n, double zeta,
                                                          double wn, pole_spec_t *ps);

pole_placement_result_t  pole_placement_result_alloc(int n, int m);
void                     pole_placement_result_free(pole_placement_result_t *ppr);

observer_gain_result_t   observer_gain_result_alloc(int n, int p);
void                     observer_gain_result_free(observer_gain_result_t *ogr);

dual_pole_placement_t    dual_pole_placement_alloc(int n, int m, int p);
void                     dual_pole_placement_free(dual_pole_placement_t *dpp);
int                      dual_pole_placement_compute(const ss_system_t *sys,
                                                     const pole_spec_t *poles,
                                                     dual_pole_placement_t *dpp);

ackermann_result_t       ackermann_result_alloc(int n);
void                     ackermann_result_free(ackermann_result_t *ar);
int                      ackermann_formula(const ss_system_t *sys,
                                           const pole_spec_t *poles,
                                           ackermann_result_t *ar);

bass_gura_result_t       bass_gura_result_alloc(int n);
void                     bass_gura_result_free(bass_gura_result_t *bg);
int                      bass_gura_formula(const ss_system_t *sys,
                                           const pole_spec_t *poles,
                                           bass_gura_result_t *bg);

duality_based_observer_t duality_based_observer_alloc(int n, int p);
void                     duality_based_observer_free(duality_based_observer_t *dbo);
int                      duality_based_observer_design(const ss_system_t *sys,
                                                       const pole_spec_t *poles,
                                                       duality_based_observer_t *dbo);

#ifdef __cplusplus
}
#endif
#endif /* DUALITY_POLE_PLACEMENT_H */
