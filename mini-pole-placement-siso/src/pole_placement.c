/**
 * @file pole_placement.c
 * @brief Pole Placement Implementation for SISO Systems
 *
 * Implements Ackermann and Bass-Gura formulas, controllability
 * analysis, characteristic polynomial, matrix polynomial,
 * canonical transform, eigenvalue sensitivity, and verification.
 *
 * Knowledge points:
 *   L1: Memory management structs  (siso_system_*, pole_spec_*, etc.)
 *   L2: controllability_matrix, is_controllable (Kalman rank)
 *   L4: ackermann_pole_placement, bass_gura_pole_placement
 *   L5: characteristic_polynomial, matrix_polynomial, controllable_canonical_transform
 *   L8: eigenvalue_sensitivity, verify_pole_placement
 */

#include "pole_placement.h"
#include "matrix_utils.h"
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ====================================================================
   L1: Memory Management
   ==================================================================== */

siso_system_t siso_system_alloc(int n)
{
    siso_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (n <= 0) { sys.n = 0; return sys; }
    sys.A = (double*)calloc((size_t)n * n, sizeof(double));
    sys.B = (double*)calloc((size_t)n, sizeof(double));
    sys.C = (double*)calloc((size_t)n, sizeof(double));
    sys.D = 0.0;
    sys.n = n;
    if (!sys.A || !sys.B || !sys.C) {
        siso_system_free(&sys);
        sys.n = 0;
    }
    return sys;
}

void siso_system_free(siso_system_t *sys)
{
    if (!sys) return;
    free(sys->A); sys->A = NULL;
    free(sys->B); sys->B = NULL;
    free(sys->C); sys->C = NULL;
    sys->D = 0.0;
    sys->n = 0;
}

pole_spec_t pole_spec_alloc(int n)
{
    pole_spec_t poles;
    memset(&poles, 0, sizeof(poles));
    if (n <= 0) return poles;
    poles.real_part = (double*)calloc((size_t)n, sizeof(double));
    poles.imag_part = (double*)calloc((size_t)n, sizeof(double));
    poles.n = n;
    if (!poles.real_part || !poles.imag_part) {
        pole_spec_free(&poles);
        poles.n = 0;
    }
    return poles;
}

void pole_spec_free(pole_spec_t *poles)
{
    if (!poles) return;
    free(poles->real_part); poles->real_part = NULL;
    free(poles->imag_part); poles->imag_part = NULL;
    poles->n = 0;
}

placement_result_t placement_result_alloc(int n)
{
    placement_result_t result;
    memset(&result, 0, sizeof(result));
    if (n <= 0) return result;
    result.K = (double*)calloc((size_t)n, sizeof(double));
    result.achieved_poles_real = (double*)calloc((size_t)n, sizeof(double));
    result.achieved_poles_imag = (double*)calloc((size_t)n, sizeof(double));
    result.n = n;
    result.success = false;
    return result;
}

void placement_result_free(placement_result_t *result)
{
    if (!result) return;
    free(result->K); result->K = NULL;
    free(result->achieved_poles_real); result->achieved_poles_real = NULL;
    free(result->achieved_poles_imag); result->achieved_poles_imag = NULL;
    result->n = 0;
    result->success = false;
}

controllability_t controllability_alloc(int n)
{
    controllability_t ctrl;
    memset(&ctrl, 0, sizeof(ctrl));
    if (n <= 0) return ctrl;
    ctrl.C_matrix = (double*)calloc((size_t)n * n, sizeof(double));
    ctrl.n = n;
    return ctrl;
}

void controllability_free(controllability_t *ctrl)
{
    if (!ctrl) return;
    free(ctrl->C_matrix); ctrl->C_matrix = NULL;
    memset(ctrl, 0, sizeof(*ctrl));
}

state_feedback_t state_feedback_alloc(int n)
{
    state_feedback_t sf;
    memset(&sf, 0, sizeof(sf));
    if (n <= 0) return sf;
    sf.K = (double*)calloc((size_t)n, sizeof(double));
    sf.closed_A = (double*)calloc((size_t)n * n, sizeof(double));
    sf.n = n;
    return sf;
}

void state_feedback_free(state_feedback_t *sf)
{
    if (!sf) return;
    free(sf->K); sf->K = NULL;
    free(sf->closed_A); sf->closed_A = NULL;
    sf->n = 0;
}

/* ====================================================================
   L2: Controllability Analysis (Kalman Rank Condition)
   ==================================================================== */

/*
 * Construct C = [B, AB, A^2 B, ..., A^{n-1} B]
 * Then compute det, condition number, and rank.
 *
 * Theorem (Kalman, 1960): (A,B) controllable iff rank(C) = n.
 * For SISO, this is equivalent to det(C) != 0.
 */
int controllability_matrix(const siso_system_t *sys, controllability_t *ctrl)
{
    if (!sys || !ctrl || !sys->A || !sys->B || sys->n <= 0) return -1;
    int n = sys->n;
    if (ctrl->n != n || !ctrl->C_matrix) return -1;

    double *Cm = ctrl->C_matrix;

    /* Column 0 = B */
    for (int i = 0; i < n; i++) {
        Cm[i * n + 0] = sys->B[i];
    }

    /* Compute A^k * B iteratively: col k = A * col (k-1) */
    for (int k = 1; k < n; k++) {
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += sys->A[i * n + j] * Cm[j * n + (k-1)];
            }
            Cm[i * n + k] = sum;
        }
    }

    /* Determinant via LU decomposition with partial pivoting */
    double *LU = (double*)malloc((size_t)n * n * sizeof(double));
    if (!LU) return -1;
    memcpy(LU, Cm, (size_t)n * n * sizeof(double));

    double det = 1.0;
    int sign = 1;
    int singular = 0;

    for (int k = 0; k < n && !singular; k++) {
        int pivot = k;
        double max_val = fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(LU[i * n + k]);
            if (v > max_val) { max_val = v; pivot = i; }
        }
        if (max_val < 1e-14) { singular = 1; det = 0.0; break; }
        if (pivot != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double t = LU[k * n + j];
                LU[k * n + j] = LU[pivot * n + j];
                LU[pivot * n + j] = t;
            }
        }
        det *= LU[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            for (int j = k + 1; j < n; j++) {
                LU[i * n + j] -= factor * LU[k * n + j];
            }
        }
    }
    free(LU);
    ctrl->det = det * sign;

    /* Estimate sigma_max via power iteration on C^T * C */
    {
        double *v = (double*)calloc((size_t)n, sizeof(double));
        if (v) {
            v[0] = 1.0;
            double lambda = 0.0;
            for (int iter = 0; iter < 50; iter++) {
                double *w = (double*)calloc((size_t)n, sizeof(double));
                if (!w) break;
                for (int i = 0; i < n; i++) {
                    double s = 0.0;
                    for (int j = 0; j < n; j++) s += Cm[i * n + j] * v[j];
                    w[i] = s;
                }
                memset(v, 0, (size_t)n * sizeof(double));
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < n; i++) {
                        v[j] += Cm[i * n + j] * w[i];
                    }
                }
                double norm = 0.0;
                for (int i = 0; i < n; i++) norm += v[i] * v[i];
                norm = sqrt(norm);
                if (norm < DBL_MIN) break;
                double lambda_new = norm;
                for (int i = 0; i < n; i++) v[i] /= norm;
                free(w);
                if (fabs(lambda_new - lambda) < 1e-10 * (1.0 + fabs(lambda_new))) {
                    lambda = lambda_new;
                    break;
                }
                lambda = lambda_new;
            }
            ctrl->sigma_max = sqrt(lambda);
            free(v);
        }
        /* Estimate sigma_min */
        if (ctrl->sigma_max > DBL_EPSILON && n > 0) {
            ctrl->sigma_min = fabs(ctrl->det) / pow(ctrl->sigma_max, (double)(n - 1));
            if (ctrl->sigma_min < DBL_MIN) ctrl->sigma_min = DBL_MIN;
        } else {
            ctrl->sigma_min = DBL_MIN;
        }
        if (ctrl->sigma_min > DBL_EPSILON) {
            ctrl->cond_number = ctrl->sigma_max / ctrl->sigma_min;
        } else {
            ctrl->cond_number = 1e308;
        }
    }

    /* Rank estimation */
    double threshold = ctrl->sigma_max * (double)n * DBL_EPSILON;
    if (fabs(ctrl->det) > threshold) {
        ctrl->rank = (double)n;
        ctrl->is_controllable = true;
    } else {
        ctrl->rank = (double)(n - 1);
        ctrl->is_controllable = false;
    }

    return 0;
}

bool is_controllable(const siso_system_t *sys)
{
    if (!sys || sys->n <= 0) return false;
    controllability_t ctrl = controllability_alloc(sys->n);
    if (ctrl.n == 0) return false;
    int ret = controllability_matrix(sys, &ctrl);
    bool result = (ret == 0) && ctrl.is_controllable;
    controllability_free(&ctrl);
    return result;
}


/* ====================================================================
   L5: Characteristic Polynomial (Faddeev-Leverrier Algorithm)
   ==================================================================== */

/*
 * Compute det(sI - A) = s^n + a_{n-1} s^{n-1} + ... + a_1 s + a_0
 * Faddeev-Leverrier (Souriau-Frame) method.
 * Output coeff[0..n]: coeff[i] = a_i, coeff[n] = 1.0
 */
int characteristic_polynomial(const double *A, int n, double *coeff)
{
    if (!A || !coeff || n <= 0) return -1;
    coeff[n] = 1.0;

    double *B = (double*)calloc((size_t)n * n, sizeof(double));
    double *M = (double*)calloc((size_t)n * n, sizeof(double));
    if (!B || !M) { free(B); free(M); return -1; }

    for (int i = 0; i < n; i++) B[i * n + i] = 1.0;

    for (int k = 1; k <= n; k++) {
        mat_mult_nn(A, B, M, n);
        double trace = 0.0;
        for (int i = 0; i < n; i++) trace += M[i * n + i];
        coeff[n - k] = -trace / (double)k;
        memcpy(B, M, (size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++) B[i * n + i] += coeff[n - k];
    }
    free(B); free(M);
    return 0;
}

/* ====================================================================
   L5: Matrix Polynomial via Horner's Method
   ==================================================================== */

int matrix_polynomial(const double *A, int n, const double *coeff, int m, double *PA)
{
    if (!A || !coeff || !PA || n <= 0 || m < 0) return -1;
    for (int i = 0; i < n * n; i++) PA[i] = 0.0;
    for (int i = 0; i < n; i++) PA[i * n + i] = coeff[m];
    if (m == 0) return 0;
    for (int k = m - 1; k >= 0; k--) {
        double *tmp = (double*)calloc((size_t)n * n, sizeof(double));
        if (!tmp) return -1;
        mat_mult_nn(A, PA, tmp, n);
        for (int i = 0; i < n * n; i++) PA[i] = tmp[i];
        for (int i = 0; i < n; i++) PA[i * n + i] += coeff[k];
        free(tmp);
    }
    return 0;
}

/* ====================================================================
   L5: Controllable Canonical Form Transformation
   ==================================================================== */

int controllable_canonical_transform(const siso_system_t *sys, double *T)
{
    if (!sys || !T || sys->n <= 0) return -1;
    int n = sys->n;

    controllability_t ctrl = controllability_alloc(n);
    if (ctrl.n == 0 || controllability_matrix(sys, &ctrl) != 0) {
        controllability_free(&ctrl); return -1;
    }

    double *a = (double*)calloc((size_t)(n + 1), sizeof(double));
    if (!a) { controllability_free(&ctrl); return -1; }
    characteristic_polynomial(sys->A, n, a);

    double *W = (double*)calloc((size_t)n * n, sizeof(double));
    if (!W) { free(a); controllability_free(&ctrl); return -1; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int idx = i + j + 1;
            if (idx < n) W[i * n + j] = a[idx];
            else if (idx == n) W[i * n + j] = 1.0;
            else W[i * n + j] = 0.0;
        }
    }
    mat_mult_nn(ctrl.C_matrix, W, T, n);
    free(W); free(a); controllability_free(&ctrl);
    return 0;
}


/* ====================================================================
   L4: Ackermann Pole Placement Formula
   ==================================================================== */

/*
 * K = e_n^T * C^{-1} * alpha_c(A)
 *
 * Algorithm:
 *  1. Verify controllability
 *  2. Expand desired poles to characteristic polynomial alpha_c(s)
 *  3. Compute alpha_c(A) via matrix polynomial evaluation
 *  4. Solve C^T * y = e_n for y (= last row of C^{-1})
 *  5. K = y^T * alpha_c(A)
 *  6. Verify by computing actual closed-loop eigenvalues
 *
 * Reference: J. Ackermann, Regelungstechnik, 1972.
 */
int ackermann_pole_placement(const siso_system_t *sys,
                              const pole_spec_t   *poles,
                              placement_result_t  *result)
{
    if (!sys || !poles || !result) return -1;
    if (sys->n <= 0 || poles->n != sys->n || result->n != sys->n) return -1;
    int n = sys->n;

    /* Step 1: Controllability check */
    controllability_t ctrl = controllability_alloc(n);
    if (ctrl.n == 0) return -1;
    if (controllability_matrix(sys, &ctrl) != 0 || !ctrl.is_controllable) {
        result->success = false;
        controllability_free(&ctrl);
        return -1;
    }
    result->condition_number = ctrl.cond_number;

    /* Step 2: Expand desired poles to polynomial prod(s - lambda_i) */
    double *alpha = (double*)calloc((size_t)(n + 1), sizeof(double));
    if (!alpha) { controllability_free(&ctrl); return -1; }
    {
        /* Polynomial multiplication starting from (s - lambda_0) */
        double *poly = (double*)calloc((size_t)(n + 2), sizeof(double));
        if (!poly) { free(alpha); controllability_free(&ctrl); return -1; }
        poly[0] = -poles->real_part[0];
        poly[1] = 1.0;
        int deg = 1;

        for (int i = 1; i < n; i++) {
            double re = poles->real_part[i];
            double im = poles->imag_part[i];

            if (fabs(im) < 1e-15) {
                /* Real pole: multiply current poly by (s - re) */
                for (int j = deg; j >= 1; j--) {
                    poly[j] = poly[j-1] - re * poly[j];
                }
                poly[0] = -re * poly[0];
                deg++;
            } else {
                /* Complex conjugate pair: multiply by (s^2 - 2*re*s + re^2+im^2) */
                double b1 = -2.0 * re;
                double b0 = re * re + im * im;
                double *np = (double*)calloc((size_t)(n + 2), sizeof(double));
                if (!np) { free(poly); free(alpha); controllability_free(&ctrl); return -1; }
                for (int j = 0; j <= deg; j++) {
                    np[j]   += b0 * poly[j];
                    np[j+1] += b1 * poly[j];
                    np[j+2] += poly[j];
                }
                deg += 2;
                memcpy(poly, np, (size_t)(deg + 1) * sizeof(double));
                free(np);
                i++; /* skip conjugate */
            }
        }
        for (int i = 0; i <= n; i++) alpha[i] = (i <= deg) ? poly[i] : 0.0;
        if (fabs(alpha[n]) > 1e-15) {
            for (int i = 0; i <= n; i++) alpha[i] /= alpha[n];
        }
        free(poly);
    }

    /* Step 3: alpha_c(A) */
    double *alpha_A = (double*)calloc((size_t)n * n, sizeof(double));
    if (!alpha_A) { free(alpha); controllability_free(&ctrl); return -1; }
    if (matrix_polynomial(sys->A, n, alpha, n, alpha_A) != 0) {
        free(alpha_A); free(alpha); controllability_free(&ctrl);
        result->success = false; return -1;
    }

    /* Step 4: Solve C^T * y = e_n (last row of C^{-1}) */
    double *y = (double*)calloc((size_t)n, sizeof(double));
    if (!y) { free(alpha_A); free(alpha); controllability_free(&ctrl); return -1; }

    {
        /* Gaussian elimination on augmented matrix [C^T | e_n] */
        int n1 = n + 1;
        double *aug = (double*)calloc((size_t)n * n1, sizeof(double));
        if (!aug) { free(y); free(alpha_A); free(alpha); controllability_free(&ctrl); return -1; }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                aug[i * n1 + j] = ctrl.C_matrix[j * n + i]; /* C^T */
            }
            aug[i * n1 + n] = (i == n - 1) ? 1.0 : 0.0;
        }
        int singular_g = 0;
        for (int col = 0; col < n && !singular_g; col++) {
            int prow = col;
            double pmax = fabs(aug[col * n1 + col]);
            for (int row = col + 1; row < n; row++) {
                double v = fabs(aug[row * n1 + col]);
                if (v > pmax) { pmax = v; prow = row; }
            }
            if (pmax < 1e-14) { singular_g = 1; break; }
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
        if (!singular_g) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = aug[i * n1 + n];
                for (int j = i + 1; j < n; j++) sum -= aug[i * n1 + j] * y[j];
                y[i] = sum / aug[i * n1 + i];
            }
        }
        free(aug);
        if (singular_g) {
            free(y); free(alpha_A); free(alpha);
            controllability_free(&ctrl);
            result->success = false; return -1;
        }
    }

    /* Step 5: K = y^T * alpha_c(A) */
    for (int col = 0; col < n; col++) {
        double sum = 0.0;
        for (int i = 0; i < n; i++) {
            sum += y[i] * alpha_A[i * n + col];
        }
        result->K[col] = sum;
    }

    /* Step 6: Verify */
    {
        double *re = (double*)calloc((size_t)n, sizeof(double));
        double *im = (double*)calloc((size_t)n, sizeof(double));
        if (re && im) {
            verify_pole_placement(sys->A, sys->B, result->K, n, re, im);
            result->max_error = 0.0;
            for (int i = 0; i < n; i++) {
                double dr = re[i] - poles->real_part[i];
                double di = im[i] - poles->imag_part[i];
                double err = sqrt(dr*dr + di*di);
                if (err > result->max_error) result->max_error = err;
                result->achieved_poles_real[i] = re[i];
                result->achieved_poles_imag[i] = im[i];
            }
        }
        free(re); free(im);
    }

    result->success = true;
    free(y); free(alpha_A); free(alpha);
    controllability_free(&ctrl);
    return 0;
}


/* ====================================================================
   L4: Bass-Gura Pole Placement Formula
   ==================================================================== */

/*
 * K = (alpha - a)^T * T^{-1}
 *
 * Where:
 *   alpha = desired closed-loop characteristic polynomial coefficients
 *   a     = open-loop characteristic polynomial coefficients
 *   T     = C * W (controllability canonical transformation)
 *
 * The Bass-Gura formula avoids computing A^n, providing better
 * numerical stability than Ackermann for high-order systems.
 *
 * Reference: R.W. Bass & I. Gura, Proc. JACC, 1965.
 */
int bass_gura_pole_placement(const siso_system_t *sys,
                              const pole_spec_t   *poles,
                              placement_result_t  *result)
{
    if (!sys || !poles || !result) return -1;
    if (sys->n <= 0 || poles->n != sys->n || result->n != sys->n) return -1;
    int n = sys->n;

    if (!is_controllable(sys)) {
        result->success = false;
        return -1;
    }

    /* Open-loop characteristic polynomial */
    double *a = (double*)calloc((size_t)(n + 1), sizeof(double));
    if (!a) return -1;
    if (characteristic_polynomial(sys->A, n, a) != 0) { free(a); return -1; }

    /* Desired characteristic polynomial */
    double *alpha = (double*)calloc((size_t)(n + 1), sizeof(double));
    if (!alpha) { free(a); return -1; }
    {
        double *poly = (double*)calloc((size_t)(n + 2), sizeof(double));
        if (!poly) { free(alpha); free(a); return -1; }
        poly[0] = -poles->real_part[0];
        poly[1] = 1.0;
        int deg = 1;
        for (int i = 1; i < n; i++) {
            double re = poles->real_part[i];
            double im = poles->imag_part[i];
            if (fabs(im) < 1e-15) {
                for (int j = deg; j >= 1; j--)
                    poly[j] = poly[j-1] - re * poly[j];
                poly[0] = -re * poly[0];
                deg++;
            } else {
                double b1 = -2.0 * re;
                double b0 = re * re + im * im;
                double *np = (double*)calloc((size_t)(n + 2), sizeof(double));
                if (!np) { free(poly); free(alpha); free(a); return -1; }
                for (int j = 0; j <= deg; j++) {
                    np[j]   += b0 * poly[j];
                    np[j+1] += b1 * poly[j];
                    np[j+2] += poly[j];
                }
                deg += 2;
                memcpy(poly, np, (size_t)(deg + 1) * sizeof(double));
                free(np);
                i++;
            }
        }
        for (int i = 0; i <= n; i++) alpha[i] = (i <= deg) ? poly[i] : 0.0;
        if (fabs(alpha[n]) > 1e-15)
            for (int i = 0; i <= n; i++) alpha[i] /= alpha[n];
        free(poly);
    }

    /* Build Hankel W */
    double *W = (double*)calloc((size_t)n * n, sizeof(double));
    if (!W) { free(alpha); free(a); return -1; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int idx = i + j + 1;
            if (idx < n) W[i * n + j] = a[idx];
            else if (idx == n) W[i * n + j] = 1.0;
            else W[i * n + j] = 0.0;
        }
    }

    /* Controllability matrix */
    controllability_t ctrl = controllability_alloc(n);
    if (ctrl.n == 0 || controllability_matrix(sys, &ctrl) != 0) {
        free(W); free(alpha); free(a); controllability_free(&ctrl);
        result->success = false; return -1;
    }
    result->condition_number = ctrl.cond_number;

    /* T = C * W, then invert T */
    double *T = (double*)calloc((size_t)n * n, sizeof(double));
    double *Tinv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!T || !Tinv) {
        free(T); free(Tinv); free(W); free(alpha); free(a);
        controllability_free(&ctrl); return -1;
    }
    mat_mult_nn(ctrl.C_matrix, W, T, n);
    if (mat_inv(T, Tinv, n) != 0) {
        free(Tinv); free(T); free(W); free(alpha); free(a);
        controllability_free(&ctrl);
        result->success = false; return -1;
    }

    /* K = (alpha - a) * T^{-1} */
    for (int col = 0; col < n; col++) {
        double sum = 0.0;
        for (int i = 0; i < n; i++) {
            sum += (alpha[i] - a[i]) * Tinv[i * n + col];
        }
        result->K[col] = sum;
    }

    /* Verify */
    {
        double *re = (double*)calloc((size_t)n, sizeof(double));
        double *im = (double*)calloc((size_t)n, sizeof(double));
        if (re && im) {
            verify_pole_placement(sys->A, sys->B, result->K, n, re, im);
            result->max_error = 0.0;
            for (int i = 0; i < n; i++) {
                double dr = re[i] - poles->real_part[i];
                double di = im[i] - poles->imag_part[i];
                double err = sqrt(dr*dr + di*di);
                if (err > result->max_error) result->max_error = err;
                result->achieved_poles_real[i] = re[i];
                result->achieved_poles_imag[i] = im[i];
            }
        }
        free(re); free(im);
    }

    result->success = true;
    free(Tinv); free(T); free(W); free(alpha); free(a);
    controllability_free(&ctrl);
    return 0;
}


/* ====================================================================
   L8: Eigenvalue Sensitivity (Robust Pole Placement)
   ==================================================================== */

/*
 * Compute eigenvalue condition numbers for robustness analysis.
 *
 * For eigenvalue lambda with right eigenvector v and left eigenvector w:
 *   kappa(lambda) = ||v||_2 * ||w||_2 / |w^H * v|
 *
 * Large kappa indicates the eigenvalue is sensitive to perturbations,
 * important for robust pole placement (L8).
 *
 * Reference: J.H. Wilkinson, "The Algebraic Eigenvalue Problem", 1965.
 *            Trefethen & Embree, "Spectra and Pseudospectra", 2005.
 */
int eigenvalue_sensitivity(const double *A_closed, int n,
                            const double *real_parts,
                            const double *imag_parts,
                            double *sensitivity)
{
    if (!A_closed || !real_parts || !imag_parts || !sensitivity || n <= 0)
        return -1;

    for (int k = 0; k < n; k++) {
        double lambda_re = real_parts[k];

        /* Form A - lambda*I */
        double *Ashift = (double*)calloc((size_t)n * n, sizeof(double));
        if (!Ashift) continue;
        memcpy(Ashift, A_closed, (size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++) Ashift[i * n + i] -= lambda_re;

        /* Right eigenvector via inverse iteration */
        double *v = (double*)calloc((size_t)n, sizeof(double));
        if (!v) { free(Ashift); continue; }
        for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);

        for (int iter = 0; iter < 5; iter++) {
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += v[i] * v[i];
            norm = sqrt(norm);
            if (norm < 1e-15) break;
            for (int i = 0; i < n; i++) v[i] /= norm;

            /* Solve Ashift * x = v via Gaussian elimination */
            double *aug = (double*)calloc((size_t)n * (n + 1), sizeof(double));
            if (!aug) break;
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++)
                    aug[i * (n+1) + j] = Ashift[i * n + j];
                aug[i * (n+1) + n] = v[i];
            }
            for (int col = 0; col < n; col++) {
                int prow = col;
                double pmax = fabs(aug[col * (n+1) + col]);
                for (int r = col+1; r < n; r++) {
                    double pv = fabs(aug[r * (n+1) + col]);
                    if (pv > pmax) { pmax = pv; prow = r; }
                }
                if (pmax < 1e-14) break;
                if (prow != col)
                    for (int j = col; j <= n; j++) {
                        double t = aug[col*(n+1)+j];
                        aug[col*(n+1)+j] = aug[prow*(n+1)+j];
                        aug[prow*(n+1)+j] = t;
                    }
                for (int r = col+1; r < n; r++) {
                    double f = aug[r*(n+1)+col] / aug[col*(n+1)+col];
                    for (int j = col; j <= n; j++)
                        aug[r*(n+1)+j] -= f * aug[col*(n+1)+j];
                }
            }
            for (int i = n-1; i >= 0; i--) {
                double s = aug[i*(n+1)+n];
                for (int j = i+1; j < n; j++)
                    s -= aug[i*(n+1)+j] * v[j];
                v[i] = s / aug[i*(n+1)+i];
            }
            free(aug);
        }
        {
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += v[i] * v[i];
            norm = sqrt(norm);
            if (norm > 1e-15)
                for (int i = 0; i < n; i++) v[i] /= norm;
        }

        /* Left eigenvector of A (eigenvector of A^T for real lambda) */
        double *w = (double*)calloc((size_t)n, sizeof(double));
        if (w) {
            for (int i = 0; i < n; i++) w[i] = 1.0 / sqrt((double)n);
            for (int iter = 0; iter < 5; iter++) {
                double norm = 0.0;
                for (int i = 0; i < n; i++) norm += w[i] * w[i];
                norm = sqrt(norm);
                if (norm < 1e-15) break;
                for (int i = 0; i < n; i++) w[i] /= norm;

                /* Solve A^T * x = w (A^T - lambda*I for real lambda) */
                double *augT = (double*)calloc((size_t)n * (n + 1), sizeof(double));
                if (!augT) break;
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++)
                        augT[i * (n+1) + j] = A_closed[j * n + i]; /* A^T */
                    augT[i * (n+1) + i] -= lambda_re;               /* - lambda*I */
                    augT[i * (n+1) + n] = w[i];
                }
                for (int col = 0; col < n; col++) {
                    int prow = col;
                    double pmax = fabs(augT[col*(n+1)+col]);
                    for (int r = col+1; r < n; r++) {
                        double pv = fabs(augT[r*(n+1)+col]);
                        if (pv > pmax) { pmax = pv; prow = r; }
                    }
                    if (pmax < 1e-14) break;
                    if (prow != col)
                        for (int j = col; j <= n; j++) {
                            double t = augT[col*(n+1)+j];
                            augT[col*(n+1)+j] = augT[prow*(n+1)+j];
                            augT[prow*(n+1)+j] = t;
                        }
                    for (int r = col+1; r < n; r++) {
                        double f = augT[r*(n+1)+col] / augT[col*(n+1)+col];
                        for (int j = col; j <= n; j++)
                            augT[r*(n+1)+j] -= f * augT[col*(n+1)+j];
                    }
                }
                for (int i = n-1; i >= 0; i--) {
                    double s = augT[i*(n+1)+n];
                    for (int j = i+1; j < n; j++)
                        s -= augT[i*(n+1)+j] * w[j];
                    w[i] = s / augT[i*(n+1)+i];
                }
                free(augT);
            }
            {
                double norm = 0.0;
                for (int i = 0; i < n; i++) norm += w[i] * w[i];
                norm = sqrt(norm);
                if (norm > 1e-15)
                    for (int i = 0; i < n; i++) w[i] /= norm;
            }
        }

        /* Condition number */
        double dot = 0.0;
        for (int i = 0; i < n; i++) dot += v[i] * w[i];
        dot = fabs(dot);
        if (dot > 1e-15) {
            double nv = 0.0, nw = 0.0;
            for (int i = 0; i < n; i++) { nv += v[i]*v[i]; nw += w[i]*w[i]; }
            sensitivity[k] = sqrt(nv * nw) / dot;
        } else {
            sensitivity[k] = 1e308;
        }

        free(v); free(w); free(Ashift);
    }
    return 0;
}

/* ====================================================================
   L8: Verify Pole Placement (Compute Actual Closed-Loop Poles)
   ==================================================================== */

/*
 * Form A_cl = A - B*K, then compute its eigenvalues via QR.
 * Compare with desired pole locations.
 */
int verify_pole_placement(const double *A, const double *B,
                           const double *K, int n,
                           double *real_out, double *imag_out)
{
    if (!A || !B || !K || !real_out || !imag_out || n <= 0) return -1;

    double *Acl = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Acl) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Acl[i * n + j] = A[i * n + j] - B[i] * K[j];
        }
    }

    int ret = mat_eigen_qr(Acl, n, real_out, imag_out, 500, 1e-12);
    free(Acl);
    return ret;
}

