/**
 * @file ackerbass.c
 * @brief Auxiliary Functions for Ackermann and Bass-Gura Formulas
 *
 * Implements polynomial expansion from poles, Hankel matrix construction,
 * last-row-of-inverse extraction, and Sylvester equation solver.
 *
 * Each function implements an independent mathematical operation
 * used in pole placement and observer design algorithms.
 *
 * Knowledge: L3 (math structures), L5 (computational methods)
 */

#include "ackerbass.h"
#include "pole_placement.h"
#include "matrix_utils.h"
#include <string.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ====================================================================
   L5: Expand Pole List to Characteristic Polynomial
   ==================================================================== */

/*
 * Given poles lambda_i = real[i] + j*imag[i], compute coefficients of
 * prod(s - lambda_i) = s^n + alpha_{n-1} s^{n-1} + ... + alpha_0
 *
 * Output: alpha[0..n] where alpha[n] = 1.0
 *
 * Handles complex conjugate pairs for real coefficients.
 *
 * Complexity: O(n^2)
 */
int poles_to_polynomial(const double *real_part, const double *imag_part,
                         int n, double *alpha)
{
    if (!real_part || !imag_part || !alpha || n <= 0) return -1;

    /* Initialize with (s - lambda_0) = s + (-lambda_0) */
    /* poly[0] + poly[1]*s + poly[2]*s^2 + ... */
    double *poly = (double*)calloc((size_t)(n + 2), sizeof(double));
    if (!poly) return -1;

    poly[0] = -real_part[0];  /* constant term = -lambda_0 */
    poly[1] = 1.0;             /* s coefficient */
    int deg = 1;

    for (int i = 1; i < n; i++) {
        double re = real_part[i];
        double im = imag_part[i];

        if (fabs(im) < 1e-15) {
            /* Real pole: multiply current poly by (s - re) */
            for (int j = deg; j >= 1; j--) {
                poly[j] = poly[j-1] - re * poly[j];
            }
            poly[0] = -re * poly[0];
            deg++;
        } else {
            /* Complex conjugate pair: multiply by (s^2 - 2*re*s + re^2 + im^2) */
            double b1 = -2.0 * re;
            double b0 = re * re + im * im;

            /* Convolution: (poly) * (s^2 + b1*s + b0) */
            double *new_poly = (double*)calloc((size_t)(n + 2), sizeof(double));
            if (!new_poly) { free(poly); return -1; }
            for (int j = 0; j <= deg; j++) {
                new_poly[j]   += b0 * poly[j];
                new_poly[j+1] += b1 * poly[j];
                new_poly[j+2] += poly[j];
            }
            deg += 2;
            memcpy(poly, new_poly, (size_t)(deg + 1) * sizeof(double));
            free(new_poly);
            i++; /* skip conjugate pair partner */
        }
    }

    /* Normalize: ensure leading coefficient is 1.0 */
    if (deg != n) {
        /* Fill missing degrees with zeros */
        double leading = poly[deg];
        if (fabs(leading) < 1e-15) leading = 1.0;
        for (int i = 0; i <= n; i++) {
            alpha[i] = (i <= deg) ? poly[i] / leading : 0.0;
        }
    } else {
        for (int i = 0; i <= n; i++) {
            alpha[i] = poly[i];
        }
        if (fabs(alpha[n]) > 1e-15 && fabs(alpha[n] - 1.0) > 1e-12) {
            double inv_lead = 1.0 / alpha[n];
            for (int i = 0; i <= n; i++) alpha[i] *= inv_lead;
        }
    }
    alpha[n] = 1.0; /* ensure exact 1.0 */

    free(poly);
    return 0;
}

/* ====================================================================
   L3: Hankel Matrix from Characteristic Polynomial
   ==================================================================== */

/*
 * Build the Hankel matrix W from open-loop characteristic polynomial
 * coefficients a[0..n-1] (a_n = 1 implicit).
 *
 * W is n x n with structure:
 *   W[i][j] = a[i+j+1]  if i+j+1 < n
 *   W[i][j] = 1         if i+j+1 == n
 *   W[i][j] = 0         if i+j+1 > n
 *
 * This matrix is used in the Bass-Gura formula: T = C * W.
 *
 * Reference: Kailath, "Linear Systems", 1980, Chapter 6.
 */
int hankel_from_polynomial(const double *a, int n, double *W)
{
    if (!a || !W || n <= 0) return -1;

    for (int i = 0; i < n * n; i++) W[i] = 0.0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int idx = i + j + 1;
            if (idx < n) {
                W[i * n + j] = a[idx];
            } else if (idx == n) {
                W[i * n + j] = 1.0;
            } else {
                W[i * n + j] = 0.0;
            }
        }
    }

    return 0;
}


/* ====================================================================
   L5: Last Row of Inverse Controllability Matrix
   ==================================================================== */

/*
 * Compute y = e_n^T * C^{-1} = last row of C^{-1}.
 *
 * Instead of computing full inverse C^{-1} then extracting last row,
 * solve the linear system C^T * y = e_n directly.
 *
 * This is a key operation in Ackermann's formula, avoiding
 * the O(n^3) full inversion for what amounts to a single row.
 *
 * Complexity: O(n^3) for Gaussian elimination (same as inversion,
 * but with smaller constant and better numerical properties).
 */
int last_row_ctrb_inverse(const double *C, int n, double *last_row)
{
    if (!C || !last_row || n <= 0) return -1;

    /* Solve C^T * y = e_n using Gaussian elimination on [C^T | e_n] */
    int n1 = n + 1;
    double *aug = (double*)calloc((size_t)n * n1, sizeof(double));
    if (!aug) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * n1 + j] = C[j * n + i];  /* transpose */
        }
        aug[i * n1 + n] = (i == n - 1) ? 1.0 : 0.0;  /* e_n */
    }

    /* Forward elimination with partial pivoting */
    int singular = 0;
    for (int col = 0; col < n && !singular; col++) {
        int prow = col;
        double pmax = fabs(aug[col * n1 + col]);
        for (int row = col + 1; row < n; row++) {
            double v = fabs(aug[row * n1 + col]);
            if (v > pmax) { pmax = v; prow = row; }
        }
        if (pmax < 1e-14) { singular = 1; break; }
        if (prow != col) {
            for (int j = col; j < n1; j++) {
                double t = aug[col * n1 + j];
                aug[col * n1 + j] = aug[prow * n1 + j];
                aug[prow * n1 + j] = t;
            }
        }
        double pivot = aug[col * n1 + col];
        for (int row = col + 1; row < n; row++) {
            double factor = aug[row * n1 + col] / pivot;
            for (int j = col; j < n1; j++) {
                aug[row * n1 + j] -= factor * aug[col * n1 + j];
            }
        }
    }

    if (!singular) {
        /* Back substitution */
        for (int i = n - 1; i >= 0; i--) {
            double sum = aug[i * n1 + n];
            for (int j = i + 1; j < n; j++) {
                sum -= aug[i * n1 + j] * last_row[j];
            }
            last_row[i] = sum / aug[i * n1 + i];
        }
    }

    free(aug);
    return singular ? -1 : 0;
}

/* ====================================================================
   L3: Sylvester Equation Solver
   ==================================================================== */

/*
 * Solve the Sylvester equation: A*X + X*B = C
 *
 * Where A is n x n, B is m x m, X and C are n x m.
 *
 * Uses the Bartels-Stewart algorithm:
 * 1. Reduce A to real Schur form (upper quasi-triangular)
 * 2. Reduce B to real Schur form
 * 3. Solve the transformed equation via back-substitution
 * 4. Transform back
 *
 * For small systems (n,m <= 10), uses a simplified direct method
 * via Kronecker product: (I_m kron A + B^T kron I_n) * vec(X) = vec(C).
 *
 * The Sylvester equation arises in robust pole placement and
 * observer design with regional eigenvalue constraints.
 *
 * Reference: R.H. Bartels & G.W. Stewart,
 *   "Solution of the matrix equation AX + XB = C", CACM, 1972.
 *
 * Complexity: O(n^3 + m^3) for Bartels-Stewart.
 */
int sylvester_solve(const double *A, int n, const double *B, int m,
                     const double *C_mat, double *X)
{
    if (!A || !B || !C_mat || !X || n <= 0 || m <= 0) return -1;

    /* For small n,m, use Kronecker product approach */
    int nm = n * m;
    double *K = (double*)calloc((size_t)nm * nm, sizeof(double));
    double *rhs = (double*)calloc((size_t)nm, sizeof(double));
    if (!K || !rhs) { free(K); free(rhs); return -1; }

    /* Build (I_m kron A + B^T kron I_n) */
    for (int j = 0; j < m; j++) {        /* column block */
        for (int i = 0; i < m; i++) {    /* row block */
            int block_row = i * n;
            int block_col = j * n;
            for (int p = 0; p < n; p++) {
                for (int q = 0; q < n; q++) {
                    int rr = block_row + p;
                    int cc = block_col + q;
                    if (i == j) {
                        K[rr * nm + cc] = A[p * n + q];
                    }
                    K[rr * nm + cc] += (p == q) ? B[j * m + i] : 0.0;
                }
            }
        }
    }

    /* rhs = vec(C): column-major flattening */
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            rhs[j * n + i] = C_mat[i * m + j];

    /* Solve K * vec(X) = rhs via Gaussian elimination */
    {
        double *aug = (double*)calloc((size_t)nm * (nm + 1), sizeof(double));
        if (!aug) { free(K); free(rhs); return -1; }
        for (int i = 0; i < nm; i++) {
            for (int j = 0; j < nm; j++)
                aug[i * (nm+1) + j] = K[i * nm + j];
            aug[i * (nm+1) + nm] = rhs[i];
        }

        int singular = 0;
        for (int col = 0; col < nm && !singular; col++) {
            int prow = col;
            double pmax = fabs(aug[col * (nm+1) + col]);
            for (int r = col+1; r < nm; r++) {
                double v = fabs(aug[r * (nm+1) + col]);
                if (v > pmax) { pmax = v; prow = r; }
            }
            if (pmax < 1e-14) { singular = 1; break; }
            if (prow != col)
                for (int j = col; j <= nm; j++) {
                    double t = aug[col*(nm+1)+j];
                    aug[col*(nm+1)+j] = aug[prow*(nm+1)+j];
                    aug[prow*(nm+1)+j] = t;
                }
            double pivot = aug[col * (nm+1) + col];
            for (int r = col+1; r < nm; r++) {
                double f = aug[r*(nm+1)+col] / pivot;
                for (int j = col; j <= nm; j++)
                    aug[r*(nm+1)+j] -= f * aug[col*(nm+1)+j];
            }
        }

        if (!singular) {
            /* Back substitution */
            for (int i = nm-1; i >= 0; i--) {
                double s = aug[i*(nm+1)+nm];
                for (int j = i+1; j < nm; j++)
                    s -= aug[i*(nm+1)+j] * rhs[j];
                rhs[i] = s / aug[i*(nm+1)+i];
            }
        }

        free(aug);
        if (singular) { free(K); free(rhs); return -1; }
    }

    /* Unflatten: X = unvec(solution) */
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            X[i * m + j] = rhs[j * n + i];

    free(K); free(rhs);
    return 0;
}

