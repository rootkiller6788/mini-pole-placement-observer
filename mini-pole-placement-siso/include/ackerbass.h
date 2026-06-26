#ifndef ACKERBASS_H
#define ACKERBASS_H
#include "pole_placement.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Ackermann and Bass-Gura formula implementations.
 * These are the two classical pole placement formulas for SISO systems.
 */

/**
 * Compute desired characteristic polynomial coefficients from pole list.
 * Given poles lambda_i = real_part[i] + j*imag_part[i],
 * expands prod(s - lambda_i) = s^n + alpha_{n-1} s^{n-1} + ... + alpha_0.
 */
int poles_to_polynomial(const double *real_part, const double *imag_part,
                         int n, double *alpha);

/**
 * Compute the Hankel matrix W from characteristic polynomial coefficients.
 * Used in Bass-Gura formula: W is n x n with structure:
 *   W[i][j] = a_{i+j+1} for i+j+1 < n else 1 if i+j+1 == n else 0
 */
int hankel_from_polynomial(const double *a, int n, double *W);

/**
 * Compute last row of inverse controllability matrix: e_n^T * C^{-1}
 * This avoids computing full inverse when only last row is needed.
 * Used in Ackermann formula.
 */
int last_row_ctrb_inverse(const double *C, int n, double *last_row);

/**
 * Solve Sylvester equation: A*X + X*B = C
 * Used in robust pole placement methods.
 * Bartels-Stewart algorithm for small systems.
 */
int sylvester_solve(const double *A, int n, const double *B, int m,
                     const double *C, double *X);

#ifdef __cplusplus
}
#endif
#endif
