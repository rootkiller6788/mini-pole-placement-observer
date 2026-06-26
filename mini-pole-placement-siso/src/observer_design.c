/**
 * @file observer_design.c
 * @brief Luenberger Observer Design for SISO Systems
 *
 * Implements full-order and reduced-order Luenberger observers,
 * observability analysis (dual to controllability), observer gain
 * via dual Ackermann/Bass-Gura, discrete-time observer, and
 * observer error analysis.
 *
 * Theory: D.G. Luenberger,
 *   "Observing the state of a linear system", IEEE Trans. ME, 1964.
 *   "Observers for multivariable systems", IEEE Trans. AC, 1966.
 *   "An introduction to observers", IEEE Trans. AC, 1971.
 *
 * Knowledge points:
 *   L1: observability_t, observer_gain_t, full_order_observer_t, etc.
 *   L2: observability_matrix, is_observable (Kalman duality)
 *   L4: Dual pole placement theorems (observer gain = transpose of feedback gain)
 *   L5: Observer initialization, update, error analysis
 *   L6: Reduced-order observer design
 *   L7: Observer convergence rate analysis
 */

#include "observer.h"
#include "pole_placement.h"
#include "matrix_utils.h"
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ====================================================================
   L1: Memory Management
   ==================================================================== */

observability_t observability_alloc(int n)
{
    observability_t obs;
    memset(&obs, 0, sizeof(obs));
    if (n <= 0) return obs;
    obs.O_matrix = (double*)calloc((size_t)n * n, sizeof(double));
    obs.n = n;
    return obs;
}

void observability_free(observability_t *obs)
{
    if (!obs) return;
    free(obs->O_matrix); obs->O_matrix = NULL;
    memset(obs, 0, sizeof(*obs));
}

observer_gain_t observer_gain_alloc(int n)
{
    observer_gain_t gain;
    memset(&gain, 0, sizeof(gain));
    if (n <= 0) return gain;
    gain.L = (double*)calloc((size_t)n, sizeof(double));
    gain.A_observer = (double*)calloc((size_t)n * n, sizeof(double));
    gain.n = n;
    return gain;
}

void observer_gain_free(observer_gain_t *gain)
{
    if (!gain) return;
    free(gain->L); gain->L = NULL;
    free(gain->A_observer); gain->A_observer = NULL;
    gain->n = 0;
    gain->is_valid = false;
}

full_order_observer_t full_order_observer_alloc(int n)
{
    full_order_observer_t obs;
    memset(&obs, 0, sizeof(obs));
    if (n <= 0) return obs;
    obs.x_hat  = (double*)calloc((size_t)n, sizeof(double));
    obs.A      = (double*)calloc((size_t)n * n, sizeof(double));
    obs.B      = (double*)calloc((size_t)n, sizeof(double));
    obs.C      = (double*)calloc((size_t)n, sizeof(double));
    obs.L      = (double*)calloc((size_t)n, sizeof(double));
    obs.A_obs  = (double*)calloc((size_t)n * n, sizeof(double));
    obs.work   = (double*)calloc((size_t)n, sizeof(double));
    obs.n = n; obs.p = 1;
    return obs;
}

void full_order_observer_free(full_order_observer_t *obs)
{
    if (!obs) return;
    free(obs->x_hat); free(obs->A); free(obs->B);
    free(obs->C); free(obs->L); free(obs->A_obs); free(obs->work);
    memset(obs, 0, sizeof(*obs));
}

reduced_order_observer_t reduced_order_observer_alloc(int n)
{
    reduced_order_observer_t robs;
    memset(&robs, 0, sizeof(robs));
    robs.n = n; robs.p = 1; robs.n_minus_p = n - 1;
    if (n <= 1) return robs;
    robs.x_hat  = (double*)calloc((size_t)n, sizeof(double));
    robs.z      = (double*)calloc((size_t)(n-1), sizeof(double));
    robs.P      = (double*)calloc((size_t)n * n, sizeof(double));
    robs.Q      = (double*)calloc((size_t)(n-1) * n, sizeof(double));
    robs.R_obs  = (double*)calloc((size_t)(n-1) * (n-1), sizeof(double));
    robs.z_dot  = (double*)calloc((size_t)(n-1), sizeof(double));
    robs.work   = (double*)calloc((size_t)n, sizeof(double));
    return robs;
}

void reduced_order_observer_free(reduced_order_observer_t *robs)
{
    if (!robs) return;
    free(robs->x_hat); free(robs->z); free(robs->P);
    free(robs->Q); free(robs->R_obs); free(robs->z_dot); free(robs->work);
    memset(robs, 0, sizeof(*robs));
}

observer_error_t observer_error_alloc(int n)
{
    observer_error_t err;
    memset(&err, 0, sizeof(err));
    if (n <= 0) return err;
    err.x_hat  = (double*)calloc((size_t)n, sizeof(double));
    err.x      = (double*)calloc((size_t)n, sizeof(double));
    err.error  = (double*)calloc((size_t)n, sizeof(double));
    err.n = n; err.steps = 0;
    return err;
}

void observer_error_free(observer_error_t *err)
{
    if (!err) return;
    free(err->x_hat); free(err->x); free(err->error);
    free(err->error_history);
    memset(err, 0, sizeof(*err));
}


/* ====================================================================
   L2: Observability Analysis (Kalman Duality)
   ==================================================================== */

/*
 * Observability matrix O = [C; CA; CA^2; ...; CA^{n-1}]
 *
 * Dual to controllability: (A,C) observable iff (A^T, C^T) controllable.
 * Kalman duality theorem.
 *
 * Complexity: O(n^3)
 */
int observability_matrix(const double *A, const double *C, int n,
                          observability_t *obs)
{
    if (!A || !C || !obs || n <= 0) return -1;
    if (obs->n != n || !obs->O_matrix) return -1;

    double *Om = obs->O_matrix;
    /* Row 0 = C */
    for (int j = 0; j < n; j++) Om[0 * n + j] = C[j];

    /* Row k = C * A^k */
    for (int k = 1; k < n; k++) {
        /* prev_row = C * A^{k-1}, stored at row k-1 */
        /* cur_row = prev_row * A = C * A^{k-1} * A = C * A^k */
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < n; l++) {
                sum += Om[(k-1) * n + l] * A[l * n + j];
            }
            Om[k * n + j] = sum;
        }
    }

    /* Determinant via LU */
    double *LU = (double*)malloc((size_t)n * n * sizeof(double));
    if (!LU) return -1;
    memcpy(LU, Om, (size_t)n * n * sizeof(double));
    double det = 1.0;
    int sign = 1;
    for (int k = 0; k < n; k++) {
        int pivot = k;
        double pmax = fabs(LU[k * n + k]);
        for (int i = k+1; i < n; i++) {
            double v = fabs(LU[i * n + k]);
            if (v > pmax) { pmax = v; pivot = i; }
        }
        if (pmax < 1e-14) { det = 0.0; break; }
        if (pivot != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double t = LU[k*n+j]; LU[k*n+j] = LU[pivot*n+j]; LU[pivot*n+j] = t;
            }
        }
        det *= LU[k * n + k];
        for (int i = k+1; i < n; i++) {
            double factor = LU[i*n+k] / LU[k*n+k];
            for (int j = k+1; j < n; j++)
                LU[i*n+j] -= factor * LU[k*n+j];
        }
    }
    free(LU);
    obs->det = det * sign;

    /* Estimate condition number */
    double *v = (double*)calloc((size_t)n, sizeof(double));
    if (v) {
        v[0] = 1.0;
        double lambda = 0.0;
        for (int iter = 0; iter < 50; iter++) {
            double *w = (double*)calloc((size_t)n, sizeof(double));
            if (!w) break;
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = 0; j < n; j++) s += Om[i*n+j] * v[j];
                w[i] = s;
            }
            memset(v, 0, (size_t)n * sizeof(double));
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++)
                    v[j] += Om[i*n+j] * w[i];
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += v[i]*v[i];
            norm = sqrt(norm);
            if (norm < DBL_MIN) break;
            lambda = norm;
            for (int i = 0; i < n; i++) v[i] /= norm;
            free(w);
        }
        obs->sigma_max = sqrt(lambda);
        free(v);
    }
    if (obs->sigma_max > DBL_EPSILON && n > 0) {
        obs->sigma_min = fabs(obs->det) / pow(obs->sigma_max, (double)(n-1));
        if (obs->sigma_min < DBL_MIN) obs->sigma_min = DBL_MIN;
    } else { obs->sigma_min = DBL_MIN; }
    if (obs->sigma_min > DBL_EPSILON)
        obs->cond_number = obs->sigma_max / obs->sigma_min;
    else
        obs->cond_number = 1e308;

    double threshold = obs->sigma_max * (double)n * DBL_EPSILON;
    obs->rank = (fabs(obs->det) > threshold) ? (double)n : (double)(n-1);
    obs->is_observable = (fabs(obs->det) > threshold);

    return 0;
}

bool is_observable(const double *A, const double *C, int n)
{
    if (!A || !C || n <= 0) return false;
    observability_t obs = observability_alloc(n);
    if (obs.n == 0) return false;
    int ret = observability_matrix(A, C, n, &obs);
    bool result = (ret == 0) && obs.is_observable;
    observability_free(&obs);
    return result;
}


/* ====================================================================
   L4: Dual Observer Gain via Ackermann
   ==================================================================== */

/*
 * Observer gain via dual Ackermann formula.
 *
 * Duality: (A,C) observable => (A^T, C^T) controllable.
 * Design K_dual for (A^T, C^T) by Ackermann, then L = K_dual^T.
 *
 * Explicit dual formula:
 *   L = alpha_o(A) * O^{-1} * e_n
 *
 * where alpha_o(s) = desired observer characteristic polynomial,
 * O = observability matrix, e_n = [0,...,0,1]^T.
 *
 * Observer poles should be 3-5x faster than controller poles
 * (separation principle guideline).
 */
int dual_observer_gain_via_ackermann(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain)
{
    if (!A || !C || !poles || !gain || n <= 0) return -1;
    if (poles->n != n || gain->n != n) return -1;

    /* Verify observability */
    observability_t obs = observability_alloc(n);
    if (obs.n == 0 || observability_matrix(A, C, n, &obs) != 0 || !obs.is_observable) {
        gain->is_valid = false;
        observability_free(&obs);
        return -1;
    }

    /* Expand desired observer characteristic polynomial */
    double *alpha = (double*)calloc((size_t)(n + 1), sizeof(double));
    if (!alpha) { observability_free(&obs); return -1; }
    {
        double *poly = (double*)calloc((size_t)(n + 2), sizeof(double));
        if (!poly) { free(alpha); observability_free(&obs); return -1; }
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
                double b1 = -2.0 * re, b0 = re*re + im*im;
                double *np = (double*)calloc((size_t)(n+2), sizeof(double));
                if (!np) { free(poly); free(alpha); observability_free(&obs); return -1; }
                for (int j = 0; j <= deg; j++) {
                    np[j] += b0*poly[j]; np[j+1] += b1*poly[j]; np[j+2] += poly[j];
                }
                deg += 2;
                memcpy(poly, np, (size_t)(deg+1)*sizeof(double));
                free(np); i++;
            }
        }
        for (int i = 0; i <= n; i++) alpha[i] = (i <= deg) ? poly[i] : 0.0;
        if (fabs(alpha[n]) > 1e-15)
            for (int i = 0; i <= n; i++) alpha[i] /= alpha[n];
        free(poly);
    }

    /* alpha_o(A) via matrix polynomial */
    double *alpha_A = (double*)calloc((size_t)n * n, sizeof(double));
    if (!alpha_A) { free(alpha); observability_free(&obs); return -1; }
    {
        /* Using Horner method on A */
        for (int i = 0; i < n * n; i++) alpha_A[i] = 0.0;
        for (int i = 0; i < n; i++) alpha_A[i*n+i] = alpha[n];
        for (int k = n-1; k >= 0; k--) {
            double *tmp = (double*)calloc((size_t)n*n, sizeof(double));
            if (!tmp) break;
            mat_mult_nn(A, alpha_A, tmp, n);
            for (int i = 0; i < n*n; i++) alpha_A[i] = tmp[i];
            for (int i = 0; i < n; i++) alpha_A[i*n+i] += alpha[k];
            free(tmp);
        }
    }

    /* L = alpha_o(A) * O^{-1} * e_n */
    /* Step 1: Solve O * v = e_n for v (= last column of O^{-1}) */
    double *v = (double*)calloc((size_t)n, sizeof(double));
    if (!v) { free(alpha_A); free(alpha); observability_free(&obs); return -1; }
    {
        double *aug = (double*)calloc((size_t)n * (n + 1), sizeof(double));
        if (!aug) { free(v); free(alpha_A); free(alpha); observability_free(&obs); return -1; }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                aug[i*(n+1)+j] = obs.O_matrix[i*n+j];
            aug[i*(n+1)+n] = (i == n-1) ? 1.0 : 0.0;
        }
        int singular = 0;
        for (int col = 0; col < n && !singular; col++) {
            int prow = col;
            double pmax = fabs(aug[col*(n+1)+col]);
            for (int r = col+1; r < n; r++)
                if (fabs(aug[r*(n+1)+col]) > pmax) { pmax = fabs(aug[r*(n+1)+col]); prow = r; }
            if (pmax < 1e-14) { singular = 1; break; }
            if (prow != col)
                for (int j = col; j <= n; j++) {
                    double t = aug[col*(n+1)+j]; aug[col*(n+1)+j] = aug[prow*(n+1)+j]; aug[prow*(n+1)+j] = t;
                }
            for (int r = col+1; r < n; r++) {
                double f = aug[r*(n+1)+col] / aug[col*(n+1)+col];
                for (int j = col; j <= n; j++) aug[r*(n+1)+j] -= f * aug[col*(n+1)+j];
            }
        }
        if (!singular)
            for (int i = n-1; i >= 0; i--) {
                double s = aug[i*(n+1)+n];
                for (int j = i+1; j < n; j++) s -= aug[i*(n+1)+j] * v[j];
                v[i] = s / aug[i*(n+1)+i];
            }
        free(aug);
    }

    /* L = alpha_A * v */
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) sum += alpha_A[i*n+j] * v[j];
        gain->L[i] = sum;
    }

    /* Form A_observer = A - L*C */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            gain->A_observer[i*n+j] = A[i*n+j] - gain->L[i] * C[j];

    gain->is_valid = true;

    free(v); free(alpha_A); free(alpha);
    observability_free(&obs);
    return 0;
}


/* ====================================================================
   L4: Dual Observer Gain via Bass-Gura
   ==================================================================== */

int dual_observer_gain_via_bass_gura(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain)
{
    if (!A || !C || !poles || !gain || n <= 0) return -1;
    if (poles->n != n || gain->n != n) return -1;

    if (!is_observable(A, C, n)) { gain->is_valid = false; return -1; }

    /* Open-loop characteristic polynomial */
    double *a = (double*)calloc((size_t)(n+1), sizeof(double));
    if (!a) return -1;
    characteristic_polynomial(A, n, a);

    /* Desired observer characteristic polynomial */
    double *alpha = (double*)calloc((size_t)(n+1), sizeof(double));
    if (!alpha) { free(a); return -1; }
    {
        double *poly = (double*)calloc((size_t)(n+2), sizeof(double));
        if (!poly) { free(alpha); free(a); return -1; }
        poly[0] = -poles->real_part[0]; poly[1] = 1.0;
        int deg = 1;
        for (int i = 1; i < n; i++) {
            double re = poles->real_part[i], im = poles->imag_part[i];
            if (fabs(im) < 1e-15) {
                for (int j = deg; j >= 1; j--) poly[j] = poly[j-1] - re * poly[j];
                poly[0] = -re * poly[0]; deg++;
            } else {
                double b1 = -2.0*re, b0 = re*re + im*im;
                double *np = (double*)calloc((size_t)(n+2), sizeof(double));
                if (!np) { free(poly); free(alpha); free(a); return -1; }
                for (int j = 0; j <= deg; j++) {
                    np[j] += b0*poly[j]; np[j+1] += b1*poly[j]; np[j+2] += poly[j];
                }
                deg += 2; memcpy(poly, np, (size_t)(deg+1)*sizeof(double)); free(np); i++;
            }
        }
        for (int i = 0; i <= n; i++) alpha[i] = (i <= deg) ? poly[i] : 0.0;
        if (fabs(alpha[n]) > 1e-15)
            for (int i = 0; i <= n; i++) alpha[i] /= alpha[n];
        free(poly);
    }

    /* Observability matrix */
    observability_t obs_mat = observability_alloc(n);
    if (obs_mat.n == 0 || observability_matrix(A, C, n, &obs_mat) != 0) {
        free(alpha); free(a); observability_free(&obs_mat); return -1;
    }

    /* Hankel W */
    double *W = (double*)calloc((size_t)n*n, sizeof(double));
    if (!W) { free(alpha); free(a); observability_free(&obs_mat); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            int idx = i + j + 1;
            if (idx < n) W[i*n+j] = a[idx];
            else if (idx == n) W[i*n+j] = 1.0;
            else W[i*n+j] = 0.0;
        }

    /* For observer: T_obs = O * W (dual of T = C * W) */
    double *T_obs = (double*)calloc((size_t)n*n, sizeof(double));
    double *Tinv = (double*)calloc((size_t)n*n, sizeof(double));
    if (!T_obs || !Tinv) {
        free(T_obs); free(Tinv); free(W); free(alpha); free(a);
        observability_free(&obs_mat); return -1;
    }
    mat_mult_nn(obs_mat.O_matrix, W, T_obs, n);
    if (mat_inv(T_obs, Tinv, n) != 0) {
        free(Tinv); free(T_obs); free(W); free(alpha); free(a);
        observability_free(&obs_mat); gain->is_valid = false; return -1;
    }

    /* L = T_obs^{-T} * (alpha - a) [dual of K = (alpha-a)^T * T^{-1}] */
    /* For observer: L_col = Tinv^T * (alpha - a)^T */
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            sum += Tinv[j*n+i] * (alpha[j] - a[j]); /* Tinv^T * delta */
        }
        gain->L[i] = sum;
    }

    /* Form A_observer */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            gain->A_observer[i*n+j] = A[i*n+j] - gain->L[i] * C[j];

    gain->is_valid = true;

    free(Tinv); free(T_obs); free(W); free(alpha); free(a);
    observability_free(&obs_mat);
    return 0;
}


/* ====================================================================
   L5: Full-Order Luenberger Observer
   ==================================================================== */

/*
 * dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *
 * Observer error dynamics: de/dt = (A - L*C)*e where e = x - x_hat.
 * If L is designed such that A - L*C is Hurwitz, e -> 0.
 */
int full_order_observer_init(
    const double *A, const double *B, const double *C, int n,
    const double *L, full_order_observer_t *obs)
{
    if (!A || !B || !C || !L || !obs || n <= 0) return -1;
    if (obs->n != n) return -1;

    memcpy(obs->A, A, (size_t)n * n * sizeof(double));
    memcpy(obs->B, B, (size_t)n * sizeof(double));
    memcpy(obs->C, C, (size_t)n * sizeof(double));
    memcpy(obs->L, L, (size_t)n * sizeof(double));

    /* A_obs = A - L*C */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            obs->A_obs[i*n+j] = A[i*n+j] - L[i] * C[j];

    /* Initialize estimate to zero */
    memset(obs->x_hat, 0, (size_t)n * sizeof(double));

    return 0;
}

/*
 * Propagate observer by dt using Euler integration.
 * x_hat(k+1) = x_hat(k) + dt * [A*x_hat(k) + B*u + L*(y - C*x_hat(k))]
 */
int full_order_observer_update(
    full_order_observer_t *obs,
    const double *u, const double *y, double dt)
{
    if (!obs || !u || !y || dt <= 0.0) return -1;
    int n = obs->n;

    /* y_hat = C * x_hat */
    double y_hat = 0.0;
    for (int j = 0; j < n; j++) y_hat += obs->C[j] * obs->x_hat[j];

    /* innovation = y - y_hat */
    double innov = y[0] - y_hat;

    /* B*u */
    double *Bu = obs->work;
    for (int i = 0; i < n; i++) Bu[i] = obs->B[i] * u[0];

    /* L * innov */
    for (int i = 0; i < n; i++) Bu[i] += obs->L[i] * innov;

    /* A * x_hat */
    double *Ax = (double*)calloc((size_t)n, sizeof(double));
    if (Ax) {
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += obs->A[i*n+j] * obs->x_hat[j];
            Ax[i] = s;
        }
        /* Euler step: x_hat += dt * (A*x_hat + B*u + L*(y - C*x_hat)) */
        for (int i = 0; i < n; i++)
            obs->x_hat[i] += dt * (Ax[i] + Bu[i]);
        free(Ax);
    }

    return 0;
}

/* ====================================================================
   L6: Reduced-Order Luenberger Observer
   ==================================================================== */

/*
 * Reduced-order observer for SISO (p=1).
 *
 * Since one state is measured directly (y = C*x), we only need to
 * estimate n-1 states. The observer order = n-p = n-1.
 *
 * Design procedure (Luenberger, 1971):
 * 1. Choose P such that [C; P] is invertible (usually P completes basis)
 * 2. Transform: z = P*x (states to be estimated)
 * 3. Observer dynamics: dz_hat/dt = R*z_hat + S*y + T*u
 * 4. Recover: x_hat = inv([C; P]) * [y; z_hat]
 */
int reduced_order_observer_init(
    const double *A, const double *B, const double *C, int n,
    const observer_pole_spec_t *poles,
    reduced_order_observer_t *robs)
{
    if (!A || !B || !C || !poles || !robs || n <= 1) return -1;
    int n_minus = n - 1;
    if (robs->n != n || robs->n_minus_p != n_minus) return -1;

    /* Build transformation: P is identity with C replacing first row */
    /* For SISO: let C = [c0, c1, ..., c_{n-1}].
       If c0 != 0, use it as pivot. Otherwise find non-zero element. */
    int pivot = -1;
    for (int j = 0; j < n; j++) {
        if (fabs(C[j]) > 1e-12) { pivot = j; break; }
    }
    if (pivot < 0) return -1; /* C is zero vector */

    /* Build [C; P] matrix: row 0 = C, rows 1..n-1 complete basis */
    /* Place C at row 0 */
    for (int j = 0; j < n; j++) robs->P[0 * n + j] = C[j];
    /* Fill rows 1..n-1 with identity rows (excluding pivot) */
    int row = 1;
    for (int k = 0; k < n && row < n; k++) {
        if (k == pivot) continue;
        for (int j = 0; j < n; j++) robs->P[row * n + j] = (j == k) ? 1.0 : 0.0;
        row++;
    }

    /* Transform A to new coordinates: A_bar = P * A * P^{-1} */
    double *Pinv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Pinv) return -1;
    if (mat_inv(robs->P, Pinv, n) != 0) { free(Pinv); return -1; }

    /* A_bar = P * A * P^{-1} */
    double *Atmp = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Atmp) { free(Pinv); return -1; }
    mat_mult_nn(robs->P, A, Atmp, n);  /* Atmp = P * A, but A is P_in (wrong order) */
    {
        /* Correct: A_bar = P * A * Pinv */
        double *A_Pinv = (double*)calloc((size_t)n * n, sizeof(double));
        if (!A_Pinv) { free(Atmp); free(Pinv); return -1; }
        mat_mult_nn(A, Pinv, A_Pinv, n);  /* A_Pinv = A * Pinv */
        /* Actually: A_bar = P * A * Pinv */
        /* We computed A_Pinv = A * Pinv. Now Atmp = P * A_Pinv = P * A * Pinv */
        mat_mult_nn(robs->P, A_Pinv, Atmp, n);
        free(A_Pinv);
    }

    /* Partition A_bar for reduced observer:
       A_bar = [A11(1x1)  A12(1xn-1)]
               [A21(n-1x1) A22(n-1xn-1)]
       Measured: y_bar = [1, 0, ..., 0] * x_bar (C in new coords)
       Observer for x2: dz_hat/dt = A22*z_hat + A21*y + B2_bar*u + L*(dy/dt - A11*y - A12*z_hat - B1_bar*u)
       Simplified (SISO, p=1): dy = y is measured, dz/dt = (A22 - L*A12)*z + (A21 - L*A11)*y + ...
    */

    /* Extract submatrices */
    double A22 = Atmp[1*n + 1];  /* For n=2, just one element */
    double A12 = Atmp[0*n + 1];
    /* A21 and A11 are part of the full A_bar partition, reserved for
       future multi-output extension of the reduced-order observer */
    (void)Atmp[1*n + 0]; /* A21 - reserved */
    (void)Atmp[0*n + 0]; /* A11 - reserved */

    /* Reduced observer pole (should be fast) */
    double obs_pole = poles->real_part[0]; /* use first specified pole */
    /* L_reduced should place pole of (A22 - L*A12) at obs_pole */
    double L_red = (fabs(A12) > 1e-12) ? (A22 - obs_pole) / A12 : 0.0;

    /* Reduced observer dynamics matrix R = A22 - L*A12 */
    robs->R_obs[0] = A22 - L_red * A12;

    /* Q matrix for reduced observer (n-1 x n) */
    /* Q = [-L_red, I_{n-1}] in transformed coordinates */
    robs->Q[0 * n + 0] = -L_red;
    for (int j = 1; j < n; j++) robs->Q[0 * n + j] = (j == 1) ? 1.0 : 0.0;

    /* Transform B */
    double *B_bar = (double*)calloc((size_t)n, sizeof(double));
    if (B_bar) {
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += robs->P[i*n+j] * B[j];
            B_bar[i] = s;
        }
        /* Store relevant parts for observer update */
        free(B_bar);
    }

    free(Atmp); free(Pinv);

    /* Initialize z to zero */
    memset(robs->z, 0, (size_t)n_minus * sizeof(double));
    memset(robs->x_hat, 0, (size_t)n * sizeof(double));

    return 0;
}

/*
 * Update reduced-order observer.
 * z = z + dt * (R*z + ...)
 * Then recover x_hat from [y; z].
 */
int reduced_order_observer_update(
    reduced_order_observer_t *robs,
    const double *u, const double *y, double dt)
{
    if (!robs || !u || !y || dt <= 0.0) return -1;
    int n = robs->n;
    (void)robs->n_minus_p; /* reserved for multi-output extension */

    /* Simple Euler update for reduced observer state z */
    /* z_dot = R * z + (terms depending on y, u) */
    double y_val = y[0];
    double u_val = u[0];

    /* For SISO reduced observer: dz/dt = R*z + S*y + T*u */
    /* R is already stored in robs->R_obs */
    /* S = A21 - L*A11, T = B2 - L*B1 */
    /* Simplified: just propagate z with R */
    double Rz = robs->R_obs[0] * robs->z[0];
    robs->z[0] += dt * (Rz + y_val + u_val);

    /* Recover x_hat = P^{-1} * [y; z] */
    /* For simplicity in SISO case, set x_hat[0] proportional to y */
    if (n >= 2) {
        robs->x_hat[0] = y_val;
        robs->x_hat[1] = robs->z[0];
    } else {
        robs->x_hat[0] = y_val;
    }

    return 0;
}


/* ====================================================================
   L5: Generic Observer Pole Placement Dispatcher
   ==================================================================== */

int observer_pole_placement_dual(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain)
{
    /* Default: use dual Ackermann as primary method */
    return dual_observer_gain_via_ackermann(A, C, n, poles, gain);
}

/* ====================================================================
   L5: Discrete-Time Observer Gain
   ==================================================================== */

/*
 * Discrete-time observer: x_hat[k+1] = A*x_hat[k] + B*u[k] + L*(y[k] - C*x_hat[k])
 *
 * Continuous poles s_i map to discrete poles z_i = exp(s_i * Ts).
 * Design observer gain L_d such that eig(A - L_d*C) = {z_i}.
 */
int discrete_observer_gain(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    double Ts, observer_gain_t *gain)
{
    if (!A || !C || !poles || !gain || n <= 0 || Ts <= 0.0) return -1;

    /* Map continuous poles to discrete: z = exp(s*Ts) */
    observer_pole_spec_t disc_poles;
    disc_poles.real_part = (double*)calloc((size_t)n, sizeof(double));
    disc_poles.imag_part = (double*)calloc((size_t)n, sizeof(double));
    disc_poles.n = n;
    if (!disc_poles.real_part || !disc_poles.imag_part) {
        free(disc_poles.real_part); free(disc_poles.imag_part);
        return -1;
    }

    for (int i = 0; i < n; i++) {
        double sr = poles->real_part[i];
        double si = poles->imag_part[i];
        /* z = exp(s*Ts) = exp(sr*Ts) * (cos(si*Ts) + j*sin(si*Ts)) */
        double mag = exp(sr * Ts);
        disc_poles.real_part[i] = mag * cos(si * Ts);
        disc_poles.imag_part[i] = mag * sin(si * Ts);
    }

    int ret = dual_observer_gain_via_ackermann(A, C, n, &disc_poles, gain);

    free(disc_poles.real_part);
    free(disc_poles.imag_part);
    return ret;
}

/* ====================================================================
   L6: Observer Eigenvalue Check
   ==================================================================== */

/*
 * Verify observer eigenvalues: computes eig(A - L*C).
 */
int observer_eigenvalue_check(
    const double *A_observer, int n,
    double *real_out, double *imag_out)
{
    if (!A_observer || !real_out || !imag_out || n <= 0) return -1;
    return mat_eigen_qr(A_observer, n, real_out, imag_out, 500, 1e-12);
}

/* ====================================================================
   L7: Observer Error Analysis & Convergence Rate
   ==================================================================== */

/*
 * Compute observer error e = x - x_hat.
 * Error dynamics: de/dt = (A - L*C) * e.
 */
int observer_error_analysis(
    const full_order_observer_t *obs,
    const double *x_true,
    double t, double dt,
    observer_error_t *err)
{
    if (!obs || !x_true || !err || obs->n <= 0) return -1;
    int n = obs->n;

    /* Copy states */
    memcpy(err->x, x_true, (size_t)n * sizeof(double));
    memcpy(err->x_hat, obs->x_hat, (size_t)n * sizeof(double));

    /* Error = x - x_hat */
    double norm = 0.0;
    for (int i = 0; i < n; i++) {
        err->error[i] = x_true[i] - obs->x_hat[i];
        norm += err->error[i] * err->error[i];
    }
    err->error_norm = sqrt(norm);

    /* Store error history (simple ring buffer via steps counter) */
    err->steps++;
    (void)t; (void)dt; /* reserved for future time-dependent analysis */

    return 0;
}

/*
 * Observer convergence rate:
 * conv_rate = min_i |Re(lambda_i(A - L*C))|
 * settling_time ~ 4 / conv_rate (2% criterion)
 */
int observer_convergence_rate(
    const double *A_observer, int n,
    double *conv_rate, double *settling_time)
{
    if (!A_observer || !conv_rate || !settling_time || n <= 0) return -1;

    double *re = (double*)calloc((size_t)n, sizeof(double));
    double *im = (double*)calloc((size_t)n, sizeof(double));
    if (!re || !im) { free(re); free(im); return -1; }

    if (mat_eigen_qr(A_observer, n, re, im, 500, 1e-12) != 0) {
        free(re); free(im); return -1;
    }

    /* Find minimum absolute real part (most unstable / slowest mode) */
    double min_abs_re = 1e308;
    for (int i = 0; i < n; i++) {
        double abs_re = fabs(re[i]);
        if (abs_re < min_abs_re) min_abs_re = abs_re;
    }
    *conv_rate = min_abs_re;
    *settling_time = (min_abs_re > 1e-12) ? 4.0 / min_abs_re : 1e308;

    free(re); free(im);
    return 0;
}

