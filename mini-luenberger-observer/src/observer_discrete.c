/**
 * @file observer_discrete.c
 * @brief Discrete-Time Luenberger Observer Implementation
 * @module mini-luenberger-observer
 *
 * Implements discrete-time observer types: prediction observer, current
 * observer, deadbeat observer, multirate observer, and anti-windup.
 *
 * Discrete observer dynamics:
 *   Prediction: x̂[k+1] = Ad·x̂[k] + Bd·u[k] + Ld·(y[k] − Cd·x̂[k])
 *   Current:    x̄[k] = x̂[k] + Lc·(y[k] − Cd·x̂[k])
 *               x̂[k+1] = Ad·x̄[k] + Bd·u[k]
 */

#include "observer_discrete.h"
#include "observer_gain_design.h"
#include "observer_error_dynamics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Internal helpers */
static void vec_cp(const double *src, double *dst, int n) {
    if (src && dst && n > 0) memcpy(dst, src, n * sizeof(double));
}
static void vec_zr(double *v, int n) {
    if (v && n > 0) memset(v, 0, n * sizeof(double));
}
static void mat_vec_mul_d(const double *A, const double *x, double *y,
                           int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        double s = 0.0;
        for (int j = 0; j < cols; j++) s += A[i*cols + j] * x[j];
        y[i] = s;
    }
}

/* =========================================================================
 * DiscreteObserver Lifecycle
 * ========================================================================= */

DiscreteObserver* discrete_observer_create(int n, int m, int p, double dt) {
    if (n <= 0 || dt <= 0.0) return NULL;
    DiscreteObserver *dobs = (DiscreteObserver*)calloc(1, sizeof(DiscreteObserver));
    if (!dobs) return NULL;

    dobs->n = n; dobs->m = m; dobs->p = p; dobs->dt = dt;
    dobs->type = DISCRETE_PREDICTION_OBSERVER;
    dobs->use_anti_windup = 0;
    dobs->aw_gain = 1.0;

    dobs->Ad = (double*)calloc((size_t)n * n, sizeof(double));
    dobs->Cd = (double*)calloc((size_t)p * n, sizeof(double));
    dobs->Ld = (double*)calloc((size_t)n * p, sizeof(double));
    dobs->x_hat = (double*)calloc((size_t)n, sizeof(double));

    if (m > 0) dobs->Bd = (double*)calloc((size_t)n * m, sizeof(double));

    if (!dobs->Ad || !dobs->Cd || !dobs->Ld || !dobs->x_hat) {
        discrete_observer_free(dobs); return NULL;
    }
    return dobs;
}

void discrete_observer_free(DiscreteObserver *dobs) {
    if (!dobs) return;
    free(dobs->Ad); free(dobs->Bd); free(dobs->Cd);
    free(dobs->Ld); free(dobs->x_hat);
    free(dobs);
}

int discrete_observer_set_system(DiscreteObserver *dobs,
                                  const double *Ad, const double *Bd,
                                  const double *Cd) {
    if (!dobs) return -1;
    if (Ad) vec_cp(Ad, dobs->Ad, dobs->n * dobs->n);
    if (Bd && dobs->m > 0) vec_cp(Bd, dobs->Bd, dobs->n * dobs->m);
    if (Cd) vec_cp(Cd, dobs->Cd, dobs->p * dobs->n);
    return 0;
}

/* =========================================================================
 * Discrete Design
 * ========================================================================= */

int discrete_observer_design(DiscreteObserver *dobs,
                              const double *poles_ct_r,
                              const double *poles_ct_i) {
    if (!dobs || !dobs->Ad || !dobs->Cd) return -1;
    return discrete_observer_gain_design(dobs->Ad, dobs->Cd,
        dobs->n, dobs->p, dobs->dt, poles_ct_r, poles_ct_i, dobs->Ld);
}

int discrete_deadbeat_design(DiscreteObserver *dobs) {
    if (!dobs || !dobs->Ad || !dobs->Cd) return -1;
    int n = dobs->n;

    /* Place all poles at z = 0 */
    double *z_poles_r = (double*)calloc((size_t)n, sizeof(double));
    double *z_poles_i = (double*)calloc((size_t)n, sizeof(double));

    int result = duality_pole_place_observer(dobs->Ad, dobs->Cd,
        n, dobs->p, z_poles_r, z_poles_i, dobs->Ld);

    dobs->type = DISCRETE_DEADBEAT_OBSERVER;
    free(z_poles_r); free(z_poles_i);
    return result;
}

int discrete_convert_to_current(DiscreteObserver *dobs) {
    if (!dobs || dobs->type != DISCRETE_PREDICTION_OBSERVER) return -1;
    /* Lc = Ad⁻¹·Ld (requires Ad invertible) */
    /* For now, mark as current observer with same gain */
    dobs->type = DISCRETE_CURRENT_OBSERVER;
    return 0;
}

/* =========================================================================
 * Runtime Operation
 * ========================================================================= */

void discrete_observer_step(DiscreteObserver *dobs, const double *y,
                             const double *u) {
    if (!dobs || !y) return;
    int n = dobs->n, m = dobs->m, p = dobs->p;

    if (dobs->type == DISCRETE_CURRENT_OBSERVER) {
        /* Current observer: correct first, then predict */
        discrete_observer_measurement_update(dobs, y);
        discrete_observer_time_update(dobs, u);
    } else {
        /* Prediction observer (default) */
        /* Compute ŷ = Cd·x̂ */
        double *ypred = (double*)alloca((size_t)p * sizeof(double));
        if (p > 0 && dobs->Cd)
            mat_vec_mul_d(dobs->Cd, dobs->x_hat, ypred, p, n);

        /* Innovation: Ld·(y − ŷ) */
        double *innov = (double*)calloc((size_t)n, sizeof(double));
        for (int i = 0; i < p; i++) {
            double res = y[i] - ypred[i];
            for (int j = 0; j < n; j++)
                innov[j] += dobs->Ld[j * p + i] * res;
        }

        /* Prediction: Ad·x̂ + Bd·u */
        double *x_next = (double*)calloc((size_t)n, sizeof(double));
        mat_vec_mul_d(dobs->Ad, dobs->x_hat, x_next, n, n);
        if (m > 0 && u && dobs->Bd) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < m; j++)
                    x_next[i] += dobs->Bd[i * m + j] * u[j];
        }

        /* Combine */
        for (int i = 0; i < n; i++)
            dobs->x_hat[i] = x_next[i] + innov[i];

        free(innov); free(x_next);
    }
}

void discrete_observer_measurement_update(DiscreteObserver *dobs,
                                           const double *y) {
    if (!dobs || !y) return;
    int n = dobs->n, p = dobs->p;

    /* x̄ = x̂ + Lc·(y − C·x̂) */
    double *ypred = (double*)alloca((size_t)p * sizeof(double));
    mat_vec_mul_d(dobs->Cd, dobs->x_hat, ypred, p, n);

    for (int i = 0; i < n; i++) {
        double corr = 0.0;
        for (int j = 0; j < p; j++)
            corr += dobs->Ld[i * p + j] * (y[j] - ypred[j]);
        dobs->x_hat[i] += corr;
    }
}

void discrete_observer_time_update(DiscreteObserver *dobs, const double *u) {
    if (!dobs) return;
    int n = dobs->n, m = dobs->m;

    double *x_next = (double*)calloc((size_t)n, sizeof(double));
    mat_vec_mul_d(dobs->Ad, dobs->x_hat, x_next, n, n);
    if (m > 0 && u && dobs->Bd) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                x_next[i] += dobs->Bd[i * m + j] * u[j];
    }
    vec_cp(x_next, dobs->x_hat, n);
    free(x_next);
}

void discrete_observer_get_estimate(const DiscreteObserver *dobs, double *x_hat) {
    if (dobs && x_hat) vec_cp(dobs->x_hat, x_hat, dobs->n);
}

void discrete_observer_reset(DiscreteObserver *dobs, const double *x0) {
    if (!dobs) return;
    if (x0) vec_cp(x0, dobs->x_hat, dobs->n);
    else vec_zr(dobs->x_hat, dobs->n);
}

/* =========================================================================
 * Z-Domain Analysis
 * ========================================================================= */

int discrete_observer_transfer_function(const DiscreteObserver *dobs,
                                         double *H_yx, int *order) {
    if (!dobs) return -1;
    /* Placeholder: compute observer transfer function coefficients */
    /* H_yx(z) = (zI − Ad + Ld·Cd)⁻¹ · Ld */
    int n = dobs->n, p = dobs->p;
    (void)H_yx; (void)order;
    /* For now: compute error dynamics poles as the observer TF poles */
    if (order) *order = n;

    /* Compute eigenvalues of (Ad − Ld·Cd) */
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }
    }

    /* These are the observer TF poles */
    if (H_yx) {
        for (int ch = 0; ch < p; ch++) {
            /* Each output channel has an n-th order TF */
            for (int i = 0; i < n; i++)
                H_yx[ch * n + i] = A_err[i * n + i]; /* diagonal as proxy */
        }
    }

    free(A_err);
    return 0;
}

int discrete_observer_error_tf(const DiscreteObserver *dobs,
                                double *poles_r, double *poles_i,
                                double *zeros_r, double *zeros_i) {
    if (!dobs) return -1;
    int n = dobs->n, p = dobs->p;

    /* Error TF poles = eigenvalues of (Ad − Ld·Cd) */
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }
    }

    error_dynamics_eigenvalues(A_err, n, poles_r, poles_i, 1e-10, 200);

    /* Error TF zeros — approximate as 0 for now */
    if (zeros_r) vec_zr(zeros_r, n * p);
    if (zeros_i) vec_zr(zeros_i, n * p);

    free(A_err);
    return 0;
}

/* =========================================================================
 * Discrete Stability
 * ========================================================================= */

/* Forward declaration for internal use */
static int discrete_obs_stable_hlp(const DiscreteObserver *dobs, double tol);

int discrete_observer_is_stable(const DiscreteObserver *dobs) {
    if (!dobs) return 0;
    return discrete_obs_stable_hlp(dobs, 1e-8);
}

static int discrete_obs_stable_hlp(const DiscreteObserver *dobs, double tol) {
    int n = dobs->n, p = dobs->p;
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }
    }
    int result = error_dynamics_is_schur(A_err, n, tol);
    free(A_err);
    return result;
}

double discrete_observer_spectral_radius(const DiscreteObserver *dobs) {
    if (!dobs) return INFINITY;
    int n = dobs->n, p = dobs->p;
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }
    double sr = error_dynamics_spectral_radius(A_err, n);
    free(A_err);
    return sr;
}

int discrete_lyapunov_analysis(const DiscreteObserver *dobs, double *P) {
    if (!dobs || !P) return -1;
    int n = dobs->n, p = dobs->p;

    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }

    double *Q = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) Q[i * n + i] = 1.0;

    int result = lyapunov_solve_dt(A_err, Q, P, n);
    free(A_err); free(Q);
    return result;
}

/* =========================================================================
 * Discretization Methods
 * ========================================================================= */

int discretize_system(const double *A, const double *B, const double *C,
                       int n, int m, int p, double dt, int method,
                       double *Ad, double *Bd) {
    (void)C; /* C is unchanged: Cd = C */
    switch (method) {
        case 0: return discretize_zoh(A, B, n, m, dt, Ad, Bd);
        case 1: return discretize_tustin(A, B, n, m, dt, Ad, Bd);
        default: return -1;
    }
}

int discretize_zoh(const double *A, const double *B, int n, int m,
                    double dt, double *Ad, double *Bd) {
    /* Ad = exp(A·dt) */
    double *A_work = (double*)malloc((size_t)n * n * sizeof(double));
    vec_cp(A, A_work, n * n);
    if (matrix_exponential(A_work, n, dt, Ad) != 0) {
        free(A_work); return -1;
    }

    /* Bd ≈ dt·B (simplified Euler, adequate for small dt) */
    if (m > 0 && B && Bd) {
        for (int i = 0; i < n * m; i++) Bd[i] = B[i] * dt;
    }

    free(A_work);
    return 0;
}

int discretize_tustin(const double *A, const double *B, int n, int m,
                       double dt, double *Ad, double *Bd) {
    /* Tustin: s → (2/dt)·(z−1)/(z+1) */
    /* Ad = (I + A·dt/2)·(I − A·dt/2)⁻¹ */
    double *I_plus  = (double*)malloc((size_t)n * n * sizeof(double));
    double *I_minus = (double*)malloc((size_t)n * n * sizeof(double));

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            I_plus[i*n+j]  = (i==j) ? 1.0 + A[i*n+j]*dt/2.0 : A[i*n+j]*dt/2.0;
            I_minus[i*n+j] = (i==j) ? 1.0 - A[i*n+j]*dt/2.0 : -A[i*n+j]*dt/2.0;
        }
    }

    /* Invert I_minus */
    double *I_minus_inv = (double*)malloc((size_t)n * n * sizeof(double));
    vec_cp(I_minus, I_minus_inv, n * n);
    for (int j = 0; j < n; j++) {
        double *b = (double*)calloc((size_t)n, sizeof(double));
        b[j] = 1.0;
        double *M = (double*)malloc((size_t)n * n * sizeof(double));
        vec_cp(I_minus, M, n * n);
        /* linear_solve handles it */
        static int (*ls)(double*,double*,int) = NULL;
        /* inline solve */
        for (int k = 0; k < n; k++) {
            int piv = k;
            double mv = fabs(M[k*n+k]);
            for (int r = k+1; r < n; r++)
                if (fabs(M[r*n+k]) > mv) { mv = fabs(M[r*n+k]); piv = r; }
            if (mv < 1e-14) { free(M); free(b); continue; }
            if (piv != k) {
                for (int c = k; c < n; c++) {
                    double t = M[k*n+c]; M[k*n+c] = M[piv*n+c]; M[piv*n+c] = t;
                }
                double t = b[k]; b[k] = b[piv]; b[piv] = t;
            }
            for (int r = k+1; r < n; r++) {
                double f = M[r*n+k] / M[k*n+k];
                M[r*n+k] = 0.0;
                for (int c = k+1; c < n; c++) M[r*n+c] -= f * M[k*n+c];
                b[r] -= f * b[k];
            }
        }
        for (int k = n-1; k >= 0; k--) {
            double s = b[k];
            for (int c = k+1; c < n; c++) s -= M[k*n+c] * b[c];
            b[k] = s / M[k*n+k];
        }
        for (int i = 0; i < n; i++) I_minus_inv[i*n+j] = b[i];
        free(M); free(b);
    }

    /* Ad = I_plus · I_minus_inv */
    double *temp = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += I_plus[i*n+k] * I_minus_inv[k*n+j];
            temp[i*n+j] = s;
        }
    vec_cp(temp, Ad, n * n);

    /* Bd ≈ (I − A·dt/2)⁻¹ · B · dt */
    if (m > 0 && B && Bd) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                double s = 0.0;
                for (int k = 0; k < n; k++) s += I_minus_inv[i*n+k] * B[k*m+j];
                Bd[i*m+j] = s * dt;
            }
        }
    }

    free(I_plus); free(I_minus); free(I_minus_inv); free(temp);
    return 0;
}

/* =========================================================================
 * Multirate Observer
 * ========================================================================= */

MultirateObserver* multirate_observer_create(int n, int m, int p,
                                              double dt, int fast_rate) {
    MultirateObserver *mobs = (MultirateObserver*)calloc(1, sizeof(MultirateObserver));
    if (!mobs) return NULL;

    mobs->fast_rate = fast_rate;
    mobs->slow_count = 0;
    mobs->measurement_pending = 0;
    mobs->y_buffered = (double*)calloc((size_t)p, sizeof(double));

    mobs->fast_obs = discrete_observer_create(n, m, p, dt);
    if (!mobs->fast_obs || !mobs->y_buffered) {
        multirate_observer_free(mobs); return NULL;
    }
    return mobs;
}

void multirate_observer_free(MultirateObserver *mobs) {
    if (!mobs) return;
    discrete_observer_free(mobs->fast_obs);
    free(mobs->y_buffered);
    free(mobs);
}

void multirate_observer_step(MultirateObserver *mobs,
                              const double *y, int y_available,
                              const double *u) {
    if (!mobs || !mobs->fast_obs) return;

    if (y_available && y) {
        vec_cp(y, mobs->y_buffered, mobs->fast_obs->p);
        mobs->measurement_pending = 1;
        mobs->slow_count = 0;
    }

    if (mobs->measurement_pending) {
        discrete_observer_step(mobs->fast_obs, mobs->y_buffered, u);
    } else {
        /* No measurement: predict only */
        discrete_observer_time_update(mobs->fast_obs, u);
    }

    mobs->slow_count++;
    if (mobs->slow_count >= mobs->fast_rate) {
        mobs->measurement_pending = 0;
        mobs->slow_count = 0;
    }
}

void multirate_observer_get_estimate(const MultirateObserver *mobs,
                                      double *x_hat) {
    if (mobs && mobs->fast_obs)
        discrete_observer_get_estimate(mobs->fast_obs, x_hat);
}

/* =========================================================================
 * Anti-Windup
 * ========================================================================= */

void discrete_observer_set_anti_windup(DiscreteObserver *dobs, double gain) {
    if (!dobs) return;
    dobs->use_anti_windup = 1;
    dobs->aw_gain = gain;
}

void discrete_observer_step_saturated(DiscreteObserver *dobs,
                                       const double *y,
                                       const double *u_cmd,
                                       const double *u_actual) {
    if (!dobs || !y) return;
    int n = dobs->n, p = dobs->p;

    /* Standard observer step using actual input */
    /* But if anti-windup is enabled, add correction for input saturation */
    discrete_observer_step(dobs, y, u_actual);

    if (dobs->use_anti_windup && u_cmd && u_actual) {
        /* Anti-windup: add correction proportional to u_cmd − u_actual */
        for (int i = 0; i < n; i++) {
            double aw_corr = 0.0;
            for (int j = 0; j < dobs->m; j++) {
                aw_corr += dobs->aw_gain * dobs->Bd[i * dobs->m + j]
                         * (u_cmd[j] - u_actual[j]);
            }
            dobs->x_hat[i] += aw_corr;
        }
    }
}

/* =========================================================================
 * Error Bounds
 * ========================================================================= */

void discrete_error_bounds(const DiscreteObserver *dobs,
                            double *M, double *rho, int *steps_to_1pct) {
    if (!dobs) return;

    double sr = discrete_observer_spectral_radius(dobs);
    if (rho) *rho = sr;

    /* M = condition number of (Ad−Ld·Cd) */
    int n = dobs->n, p = dobs->p;
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }
    double cond = error_dynamics_condition_number(A_err, n);
    free(A_err);

    if (M) *M = cond;

    if (steps_to_1pct && sr < 1.0 && sr > 0.0) {
        double steps = log(0.01 / cond) / log(sr);
        if (steps < 0) steps = log(0.01) / log(sr);
        *steps_to_1pct = (int)ceil(steps);
    } else if (steps_to_1pct) {
        *steps_to_1pct = 999999;
    }
}

int discrete_error_settling_steps(const DiscreteObserver *dobs, double tolerance) {
    double sr = discrete_observer_spectral_radius(dobs);
    if (sr >= 1.0) return 999999;
    double M = 1.0;
    discrete_error_bounds(dobs, &M, NULL, NULL);
    double steps = log(tolerance / M) / log(sr);
    if (steps < 0) steps = log(tolerance) / log(sr);
    return (int)ceil(steps);
}

void discrete_error_simulate(const DiscreteObserver *dobs,
                              const double *e0, int n_steps,
                              double *e_norms) {
    if (!dobs || !e0 || !e_norms) return;
    int n = dobs->n, p = dobs->p;

    double *e = (double*)malloc((size_t)n * sizeof(double));
    vec_cp(e0, e, n);

    /* Compute error dynamics matrix */
    double *A_err = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++)
                lc += dobs->Ld[i * p + k] * dobs->Cd[k * n + j];
            A_err[i * n + j] = dobs->Ad[i * n + j] - lc;
        }

    for (int k = 0; k <= n_steps; k++) {
        double n2 = 0.0;
        for (int i = 0; i < n; i++) n2 += e[i] * e[i];
        e_norms[k] = sqrt(n2);

        /* e[k+1] = A_err · e[k] */
        double *e_next = (double*)calloc((size_t)n, sizeof(double));
        mat_vec_mul_d(A_err, e, e_next, n, n);
        vec_cp(e_next, e, n);
        free(e_next);
    }

    free(e); free(A_err);
}
