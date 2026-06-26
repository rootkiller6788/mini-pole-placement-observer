/**
 * @file pole_placement.h
 * @brief Pole Placement (Eigenvalue Assignment) for SISO Systems
 *
 * Core problem: Given a controllable pair (A,B) with B a column vector,
 * find state-feedback gain K such that (A - B*K) has specified eigenvalues.
 *
 * Reference courses:
 *   MIT 6.241, Stanford ENGR207B, Berkeley ME232, ETH 151-0555
 *   Caltech CDS 110/212, Cambridge 3F2/4F2
 *
 * Knowledge: L1 Definitions, L2 Concepts, L4 Laws, L5 Algorithms, L8 Robustness
 */

#ifndef POLE_PLACEMENT_H
#define POLE_PLACEMENT_H

#include <stddef.h>
#include <stdbool.h>
#include <stdlib.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: Core Data Structures
   ==================================================================== */

/** SISO state-space system: dx/dt = A*x + B*u, y = C*x + D*u */
typedef struct {
    double *A;      /**< n x n system matrix, row-major */
    double *B;      /**< n x 1 input column vector */
    double *C;      /**< 1 x n output row vector */
    double D;       /**< feedthrough scalar */
    int     n;      /**< system order (number of states) */
} siso_system_t;

/** State-feedback controller: u = -K*x + v */
typedef struct {
    double *K;          /**< 1 x n feedback gain row vector */
    double *closed_A;   /**< n x n closed-loop matrix (A - B*K) */
    int     n;          /**< system order */
    bool    is_valid;   /**< gain computed successfully */
} state_feedback_t;

/** Desired closed-loop pole locations */
typedef struct {
    double *real_part;  /**< real parts, length n */
    double *imag_part;  /**< imaginary parts, length n */
    int     n;          /**< number of poles */
} pole_spec_t;

/** Pole placement result with numeric diagnostics */
typedef struct {
    double *K;                    /**< computed feedback gain, 1 x n */
    double *achieved_poles_real;  /**< achieved pole real parts, length n */
    double *achieved_poles_imag;  /**< achieved pole imag parts, length n */
    double  condition_number;     /**< cond(C) = sigma_max / sigma_min */
    double  max_error;            /**< max |desired - achieved| */
    int     n;                    /**< system order */
    int     iterations;           /**< iterations used */
    bool    success;              /**< placement succeeded */
} placement_result_t;

/** Controllability analysis via Kalman rank condition */
typedef struct {
    double *C_matrix;     /**< controllability matrix, n x n */
    double  rank;         /**< numerical rank estimate */
    double  det;          /**< determinant */
    double  sigma_min;    /**< minimum singular value */
    double  sigma_max;    /**< maximum singular value */
    double  cond_number;  /**< condition number */
    int     n;            /**< system order */
    bool    is_controllable; /**< fully controllable */
} controllability_t;

/* ====================================================================
   L2: Controllability & State Feedback
   ==================================================================== */

int  controllability_matrix(const siso_system_t *sys, controllability_t *ctrl);
bool is_controllable(const siso_system_t *sys);

/* ====================================================================
   L4: Fundamental Pole Placement Laws
   ==================================================================== */

int ackermann_pole_placement(const siso_system_t *sys,
                              const pole_spec_t   *poles,
                              placement_result_t  *result);

int bass_gura_pole_placement(const siso_system_t *sys,
                              const pole_spec_t   *poles,
                              placement_result_t  *result);

/* ====================================================================
   L5: Computational Methods
   ==================================================================== */

int characteristic_polynomial(const double *A, int n, double *coeff);
int matrix_polynomial(const double *A, int n, const double *coeff, int m, double *PA);
int controllable_canonical_transform(const siso_system_t *sys, double *T);

/* ====================================================================
   L8: Robustness & Verification
   ==================================================================== */

int eigenvalue_sensitivity(const double *A_closed, int n,
                            const double *real_parts,
                            const double *imag_parts,
                            double *sensitivity);

int verify_pole_placement(const double *A, const double *B,
                           const double *K, int n,
                           double *real_out, double *imag_out);

/* Memory management */
void siso_system_free(siso_system_t *sys);
void pole_spec_free(pole_spec_t *poles);
void placement_result_free(placement_result_t *result);
void controllability_free(controllability_t *ctrl);
void state_feedback_free(state_feedback_t *sf);

siso_system_t       siso_system_alloc(int n);
pole_spec_t         pole_spec_alloc(int n);
placement_result_t  placement_result_alloc(int n);
controllability_t   controllability_alloc(int n);
state_feedback_t    state_feedback_alloc(int n);

#ifdef __cplusplus
}
#endif

#endif /* POLE_PLACEMENT_H */
