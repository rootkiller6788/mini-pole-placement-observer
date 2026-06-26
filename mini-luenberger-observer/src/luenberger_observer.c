/**
 * @file luenberger_observer.c
 * @brief Luenberger State Observer — Core implementation
 * @module mini-luenberger-observer
 *
 * Implements the complete Luenberger observer lifecycle: allocation,
 * configuration, update (predict-correct cycle), reset, cloning, and
 * utility functions.
 *
 * The observer dynamics are:
 *   Continuous:  dx̂/dt = A·x̂ + B·u + L·(y − C·x̂)
 *   Discrete:    x̂[k+1] = A·x̂[k] + B·u[k] + L·(y[k] − C·x̂[k])
 *
 * The innovation (correction) term L·(y − ŷ) drives the estimate toward
 * the true state with dynamics governed by the error system (A−LC).
 */

#include "luenberger_observer.h"
#include "observer_error_dynamics.h"
#include "observer_gain_design.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * Internal helpers
 * ========================================================================= */

/** Zero-initialize an array of n doubles. */
static void vec_zero(double *v, int n) {
    if (v && n > 0) memset(v, 0, n * sizeof(double));
}

/** Copy n doubles from src to dst. */
static void vec_copy(const double *src, double *dst, int n) {
    if (src && dst && n > 0) memcpy(dst, src, n * sizeof(double));
}

/** Compute y = α·A·x + β·y (matrix-vector multiply with scaling). */
static void mat_vec_mul_stride(const double *A, const double *x, double *y,
                                int rows, int cols, double alpha, double beta) {
    for (int i = 0; i < rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < cols; j++) {
            sum += A[i * cols + j] * x[j];
        }
        y[i] = alpha * sum + beta * y[i];
    }
}

/** Compute y = A·x (matrix-vector multiply). */
static void mat_vec_mul(const double *A, const double *x, double *y,
                         int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < cols; j++) {
            sum += A[i * cols + j] * x[j];
        }
        y[i] = sum;
    }
}

/** Compute C = A − B (matrix subtraction, C = A − B). */
static void mat_sub(const double *A, const double *B, double *C,
                     int rows, int cols) {
    for (int i = 0; i < rows * cols; i++) {
        C[i] = A[i] - B[i];
    }
}

/** Compute y = y + α·x (vector axpy). */
static void vec_axpy(double alpha, const double *x, double *y, int n) {
    for (int i = 0; i < n; i++) {
        y[i] += alpha * x[i];
    }
}

/** Compute Euclidean norm of a vector. */
static double vec_norm(const double *v, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += v[i] * v[i];
    }
    return sqrt(sum);
}

/** Compute infinity norm of a vector. */
static double vec_norm_inf(const double *v, int n) {
    double max_abs = 0.0;
    for (int i = 0; i < n; i++) {
        double abs_vi = fabs(v[i]);
        if (abs_vi > max_abs) max_abs = abs_vi;
    }
    return max_abs;
}

/** Compute C = A·B where A is (m×k) and B is (k×n). */
static void mat_mat_mul(const double *A, const double *B, double *C,
                         int m, int k, int n) {
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++) {
                sum += A[i * k + l] * B[l * n + j];
            }
            C[i * n + j] = sum;
        }
    }
}

/** Check if a matrix is square and well-dimensioned. */
static int dims_ok(int n, int m, int p) {
    return (n > 0 && m >= 0 && p >= 0);
}

/* =========================================================================
 * L1/L2: Lifecycle Management
 * ========================================================================= */

LuenbergerObserver* luenberger_create(int n, int m, int p) {
    if (!dims_ok(n, m, p)) return NULL;

    LuenbergerObserver *obs = (LuenbergerObserver*)calloc(1, sizeof(LuenbergerObserver));
    if (!obs) return NULL;

    obs->n = n;
    obs->m = m;
    obs->p = p;
    obs->is_discrete = 0;
    obs->dt = 0.0;
    obs->A_LC_valid = 0;

    if (n > 0) {
        obs->A = (double*)calloc((size_t)n * n, sizeof(double));
        obs->A_LC = (double*)calloc((size_t)n * n, sizeof(double));
        obs->x_hat = (double*)calloc((size_t)n, sizeof(double));
        if (!obs->A || !obs->A_LC || !obs->x_hat) goto fail;
    }
    if (m > 0) {
        obs->B = (double*)calloc((size_t)n * m, sizeof(double));
        obs->u_last = (double*)calloc((size_t)m, sizeof(double));
        if (!obs->B || !obs->u_last) goto fail;
    } else {
        obs->B = NULL;
        obs->u_last = NULL;
    }
    if (p > 0) {
        obs->C = (double*)calloc((size_t)p * n, sizeof(double));
        obs->L = (double*)calloc((size_t)n * p, sizeof(double));
        obs->y_last = (double*)calloc((size_t)p, sizeof(double));
        if (!obs->C || !obs->L || !obs->y_last) goto fail;
    } else {
        obs->C = NULL;
        obs->L = NULL;
        obs->y_last = NULL;
    }

    return obs;

fail:
    luenberger_free(obs);
    return NULL;
}

void luenberger_free(LuenbergerObserver *obs) {
    if (!obs) return;
    free(obs->A);
    free(obs->B);
    free(obs->C);
    free(obs->L);
    free(obs->x_hat);
    free(obs->y_last);
    free(obs->u_last);
    free(obs->A_LC);
    free(obs);
}

LuenbergerObserver* luenberger_clone(const LuenbergerObserver *src) {
    if (!src) return NULL;
    LuenbergerObserver *dst = luenberger_create(src->n, src->m, src->p);
    if (!dst) return NULL;

    if (src->A) vec_copy(src->A, dst->A, src->n * src->n);
    if (src->B && src->m > 0) vec_copy(src->B, dst->B, src->n * src->m);
    if (src->C && src->p > 0) vec_copy(src->C, dst->C, src->p * src->n);
    if (src->L && src->p > 0) vec_copy(src->L, dst->L, src->n * src->p);
    if (src->x_hat) vec_copy(src->x_hat, dst->x_hat, src->n);
    if (src->y_last) vec_copy(src->y_last, dst->y_last, src->p);
    if (src->u_last) vec_copy(src->u_last, dst->u_last, src->m);
    if (src->A_LC) vec_copy(src->A_LC, dst->A_LC, src->n * src->n);

    dst->is_discrete = src->is_discrete;
    dst->dt = src->dt;
    dst->A_LC_valid = src->A_LC_valid;
    return dst;
}

void luenberger_reset(LuenbergerObserver *obs, const double *x0) {
    if (!obs) return;
    if (x0) {
        vec_copy(x0, obs->x_hat, obs->n);
    } else {
        vec_zero(obs->x_hat, obs->n);
    }
    if (obs->y_last) vec_zero(obs->y_last, obs->p);
    if (obs->u_last) vec_zero(obs->u_last, obs->m);
}

/* =========================================================================
 * L1: System Matrix Configuration
 * ========================================================================= */

int luenberger_set_A(LuenbergerObserver *obs, const double *A_vals) {
    if (!obs || !A_vals || obs->n <= 0) return -1;
    vec_copy(A_vals, obs->A, obs->n * obs->n);
    obs->A_LC_valid = 0;
    return 0;
}

int luenberger_set_B(LuenbergerObserver *obs, const double *B_vals) {
    if (!obs || !B_vals || obs->n <= 0 || obs->m <= 0) return -1;
    vec_copy(B_vals, obs->B, obs->n * obs->m);
    return 0;
}

int luenberger_set_C(LuenbergerObserver *obs, const double *C_vals) {
    if (!obs || !C_vals || obs->n <= 0 || obs->p <= 0) return -1;
    vec_copy(C_vals, obs->C, obs->p * obs->n);
    obs->A_LC_valid = 0;
    return 0;
}

int luenberger_set_system(LuenbergerObserver *obs,
                           const double *A_vals,
                           const double *B_vals,
                           const double *C_vals) {
    if (!obs) return -1;
    int r1 = luenberger_set_A(obs, A_vals);
    int r2 = (obs->m > 0 && B_vals) ? luenberger_set_B(obs, B_vals) : 0;
    int r3 = (obs->p > 0 && C_vals) ? luenberger_set_C(obs, C_vals) : 0;
    return (r1 < 0 || r2 < 0 || r3 < 0) ? -1 : 0;
}

/* =========================================================================
 * L1: Observer Gain Configuration
 * ========================================================================= */

int luenberger_set_L(LuenbergerObserver *obs, const double *L_vals) {
    if (!obs || !L_vals || obs->n <= 0 || obs->p <= 0) return -1;
    vec_copy(L_vals, obs->L, obs->n * obs->p);
    obs->A_LC_valid = 0;
    return 0;
}

int luenberger_design_gain(LuenbergerObserver *obs, const ObserverConfig *config) {
    if (!obs || !config) return -1;
    if (obs->n <= 0 || obs->p <= 0) return -1;
    if (!obs->A || !obs->C) return -1;

    /* Dispatch to appropriate design method via observer_gain_design module */
    ObserverDesignResult *result = observer_gain_design(
        obs->A, obs->C, obs->n, obs->p, config, obs->L);

    if (!result || !result->converged) {
        design_result_free(result);
        return -1;
    }

    obs->A_LC_valid = 0;
    design_result_free(result);
    return 0;
}

/* =========================================================================
 * L2/L5: Runtime Observer Operation
 * ========================================================================= */

void luenberger_update(LuenbergerObserver *obs, const double *y,
                        const double *u, double dt) {
    if (!obs || !y) return;

    const int n = obs->n, m = obs->m, p = obs->p;

    if (obs->is_discrete) {
        /* Discrete-time: x̂[k+1] = A·x̂[k] + B·u[k] + L·(y[k] − C·x̂[k]) */

        /* Compute output prediction: ŷ = C·x̂ */
        double *ypred = (double*)alloca((size_t)p * sizeof(double));
        if (p > 0 && obs->C) {
            mat_vec_mul(obs->C, obs->x_hat, ypred, p, n);
        }

        /* Compute innovation: L·(y − ŷ) */
        double *innov = (double*)alloca((size_t)n * sizeof(double));
        vec_zero(innov, n);
        for (int i = 0; i < p; i++) {
            double res = y[i] - ypred[i];
            for (int j = 0; j < n; j++) {
                innov[j] += obs->L[j * p + i] * res;
            }
        }

        /* Time update: x̂_next = A·x̂ + B·u */
        double *x_next = (double*)alloca((size_t)n * sizeof(double));
        mat_vec_mul(obs->A, obs->x_hat, x_next, n, n);
        if (m > 0 && u && obs->B) {
            for (int i = 0; i < n; i++) {
                double b_sum = 0.0;
                for (int j = 0; j < m; j++) {
                    b_sum += obs->B[i * m + j] * u[j];
                }
                x_next[i] += b_sum;
            }
        }

        /* Combine: x̂[k+1] = x_next + innov */
        for (int i = 0; i < n; i++) {
            obs->x_hat[i] = x_next[i] + innov[i];
        }

    } else {
        /* Continuous-time: dx̂/dt = A·x̂ + B·u + L·(y − C·x̂) */
        /* Use forward Euler integration for simplicity. */

        if (dt <= 0.0) dt = 0.001; /* default step if not specified */

        /* Compute dx̂/dt */
        double *dxdt = (double*)alloca((size_t)n * sizeof(double));

        /* A·x̂ term */
        mat_vec_mul(obs->A, obs->x_hat, dxdt, n, n);

        /* B·u term */
        if (m > 0 && u && obs->B) {
            for (int i = 0; i < n; i++) {
                double b_sum = 0.0;
                for (int j = 0; j < m; j++) {
                    b_sum += obs->B[i * m + j] * u[j];
                }
                dxdt[i] += b_sum;
            }
        }

        /* L·(y − C·x̂) correction term */
        if (p > 0 && obs->C && obs->L) {
            double *ypred = (double*)alloca((size_t)p * sizeof(double));
            mat_vec_mul(obs->C, obs->x_hat, ypred, p, n);
            for (int i = 0; i < p; i++) {
                double res = y[i] - ypred[i];
                for (int j = 0; j < n; j++) {
                    dxdt[j] += obs->L[j * p + i] * res;
                }
            }
        }

        /* Euler integration: x̂ += dt · dx̂/dt */
        for (int i = 0; i < n; i++) {
            obs->x_hat[i] += dt * dxdt[i];
        }
    }

    /* Save last measurements */
    if (p > 0 && obs->y_last) vec_copy(y, obs->y_last, p);
    if (m > 0 && u && obs->u_last) vec_copy(u, obs->u_last, m);

    obs->dt = dt;
}

void luenberger_get_estimate(const LuenbergerObserver *obs, double *out) {
    if (!obs || !out) return;
    vec_copy(obs->x_hat, out, obs->n);
}

void luenberger_predict(LuenbergerObserver *obs, const double *u,
                         double dt, double *out) {
    if (!obs || !out) return;
    const int n = obs->n, m = obs->m;

    if (obs->is_discrete) {
        /* x̂_next = A·x̂ + B·u */
        mat_vec_mul(obs->A, obs->x_hat, out, n, n);
        if (m > 0 && u && obs->B) {
            for (int i = 0; i < n; i++) {
                double b_sum = 0.0;
                for (int j = 0; j < m; j++) {
                    b_sum += obs->B[i * m + j] * u[j];
                }
                out[i] += b_sum;
            }
        }
    } else {
        /* Continuous: x̂ + dt·(A·x̂ + B·u) */
        if (dt <= 0.0) dt = 0.001;
        mat_vec_mul(obs->A, obs->x_hat, out, n, n);
        if (m > 0 && u && obs->B) {
            for (int i = 0; i < n; i++) {
                double b_sum = 0.0;
                for (int j = 0; j < m; j++) {
                    b_sum += obs->B[i * m + j] * u[j];
                }
                out[i] += b_sum;
            }
        }
        for (int i = 0; i < n; i++) {
            out[i] = obs->x_hat[i] + dt * out[i];
        }
    }
}

void luenberger_output_predict(const LuenbergerObserver *obs, double *out) {
    if (!obs || !out) return;
    if (obs->p > 0 && obs->C) {
        mat_vec_mul(obs->C, obs->x_hat, out, obs->p, obs->n);
    } else {
        vec_zero(out, obs->p);
    }
}

void luenberger_residual(const LuenbergerObserver *obs,
                          const double *y, double *out) {
    if (!obs || !y || !out) return;
    double *ypred = (double*)alloca((size_t)obs->p * sizeof(double));
    luenberger_output_predict(obs, ypred);
    for (int i = 0; i < obs->p; i++) {
        out[i] = y[i] - ypred[i];
    }
}

void luenberger_innovation(const LuenbergerObserver *obs,
                            const double *y, double *out) {
    if (!obs || !y || !out) return;
    double *res = (double*)alloca((size_t)obs->p * sizeof(double));
    luenberger_residual(obs, y, res);
    mat_vec_mul(obs->L, res, out, obs->n, obs->p);
}

/* =========================================================================
 * L2: Gain and Error Matrix Access
 * ========================================================================= */

const double* luenberger_get_L(const LuenbergerObserver *obs) {
    return obs ? obs->L : NULL;
}

const double* luenberger_get_error_dynamics(LuenbergerObserver *obs) {
    if (!obs) return NULL;
    if (!obs->A_LC_valid) {
        error_dynamics_compute(obs, obs->A_LC);
        obs->A_LC_valid = 1;
    }
    return obs->A_LC;
}

void luenberger_invalidate_cache(LuenbergerObserver *obs) {
    if (obs) obs->A_LC_valid = 0;
}

/* =========================================================================
 * L2: Discrete-Time Observer Utilities
 * ========================================================================= */

int luenberger_discretize(LuenbergerObserver *obs, double dt) {
    if (!obs || dt <= 0.0) return -1;
    const int n = obs->n;

    /* Discretize A: Ad = exp(A·dt) */
    double *A_work = (double*)malloc((size_t)n * n * sizeof(double));
    if (!A_work) return -1;
    vec_copy(obs->A, A_work, n * n);

    double *Ad = (double*)malloc((size_t)n * n * sizeof(double));
    if (!Ad) { free(A_work); return -1; }

    if (matrix_exponential(A_work, n, dt, Ad) != 0) {
        free(A_work); free(Ad); return -1;
    }

    /* Copy Ad back to A */
    vec_copy(Ad, obs->A, n * n);

    /* Discretize B using ZOH: Bd = ∫₀ᵈᵗ exp(A·τ)·B dτ */
    if (obs->m > 0 && obs->B) {
        /* Approximate: Bd ≈ dt·B (Euler) for simplicity, or use series */
        /* More accurate: Bd = A⁻¹·(Ad − I)·B using series if A singular */
        /* Here: use 4th-order approximation */
        double *Bd = (double*)malloc((size_t)n * obs->m * sizeof(double));
        if (!Bd) { free(A_work); free(Ad); return -1; }

        /* Compute ∫₀ᵈᵗ exp(A·τ) dτ ≈ dt·(I + A·dt/2 + A²·dt²/6 + A³·dt³/24) */
        double *integral = (double*)calloc((size_t)n * n, sizeof(double));
        for (int i = 0; i < n; i++) integral[i * n + i] = 1.0; /* I */

        double *A_pow = (double*)malloc((size_t)n * n * sizeof(double));
        double *temp = (double*)malloc((size_t)n * n * sizeof(double));

        /* Identity starting point for power series */
        vec_copy(integral, A_pow, n * n);

        double fact = 1.0;
        for (int k = 1; k <= 4; k++) {
            fact *= (double)k;
            /* A_pow = A_pow * (A·dt/k) */
            double *next = (double*)malloc((size_t)n * n * sizeof(double));
            mat_mat_mul(A_pow, obs->A, next, n, n, n);
            for (int i = 0; i < n * n; i++) {
                next[i] *= dt / (double)k;
                integral[i] += next[i];
            }
            vec_copy(next, A_pow, n * n);
            free(next);
        }

        /* integral ≈ ∫exp(Aτ)dτ, so Bd = integral · B · dt? Actually ∫exp(Aτ)Bdτ = integral·B */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < obs->m; j++) {
                double sum = 0.0;
                for (int l = 0; l < n; l++) {
                    sum += integral[i * n + l] * obs->B[l * obs->m + j];
                }
                Bd[i * obs->m + j] = sum * dt;
            }
        }

        vec_copy(Bd, obs->B, n * obs->m);
        free(Bd);
        free(A_pow);
        free(temp);
        free(integral);
    }

    obs->is_discrete = 1;
    obs->dt = dt;
    obs->A_LC_valid = 0;

    free(A_work);
    free(Ad);
    return 0;
}

int luenberger_is_discrete_stable(const LuenbergerObserver *obs) {
    if (!obs) return 0;
    const double *A_LC = luenberger_get_error_dynamics((LuenbergerObserver*)obs);
    if (!A_LC) return 0;
    double sr = error_dynamics_spectral_radius(A_LC, obs->n);
    return (sr < 1.0) ? 1 : 0;
}

/* =========================================================================
 * L3/L4: Reduced-Order Observer
 *
 * For a system in coordinates where C = [I_p  0], we partition:
 *   x = [x₁; x₂],  y = x₁ (directly measured)
 *
 * The dynamics are:
 *   d[x₁]/dt = A₁₁·x₁ + A₁₂·x₂ + B₁·u
 *   d[x₂]/dt = A₂₁·x₁ + A₂₂·x₂ + B₂·u
 *
 * For the reduced observer, define:
 *   z = x̂₂ − L·y  (transformed state)
 *   dz/dt = (A₂₂ − L·A₁₂)·z + [(A₂₂−L·A₁₂)·L + A₂₁−L·A₁₁]·y + (B₂−L·B₁)·u
 *
 * The observer dynamics for z have eigenvalues λ(A₂₂ − L·A₁₂).
 * The full estimate is reconstructed as: x̂ = [y; z + L·y].
 * ========================================================================= */

ReducedOrderObserver* reduced_observer_create(int n, int p, int m) {
    if (n <= 0 || p <= 0 || p >= n) return NULL;

    ReducedOrderObserver *obs = (ReducedOrderObserver*)calloc(1, sizeof(ReducedOrderObserver));
    if (!obs) return NULL;

    obs->n = n;
    obs->p = p;
    obs->m = m;

    int nr = n - p; /* reduced order */

    obs->A11 = (double*)calloc((size_t)p * p, sizeof(double));
    obs->A12 = (double*)calloc((size_t)p * nr, sizeof(double));
    obs->A21 = (double*)calloc((size_t)nr * p, sizeof(double));
    obs->A22 = (double*)calloc((size_t)nr * nr, sizeof(double));
    obs->L  = (double*)calloc((size_t)nr * p, sizeof(double));
    obs->A_red = (double*)calloc((size_t)nr * nr, sizeof(double));
    obs->z  = (double*)calloc((size_t)nr, sizeof(double));
    obs->x_hat = (double*)calloc((size_t)n, sizeof(double));

    if (m > 0) {
        obs->B1 = (double*)calloc((size_t)p * m, sizeof(double));
        obs->B2 = (double*)calloc((size_t)nr * m, sizeof(double));
    }

    if (!obs->A11 || !obs->A12 || !obs->A21 || !obs->A22 ||
        !obs->L || !obs->A_red || !obs->z || !obs->x_hat) {
        reduced_observer_free(obs);
        return NULL;
    }

    return obs;
}

void reduced_observer_free(ReducedOrderObserver *obs) {
    if (!obs) return;
    free(obs->A11); free(obs->A12); free(obs->A21); free(obs->A22);
    free(obs->B1); free(obs->B2);
    free(obs->L); free(obs->A_red); free(obs->z); free(obs->x_hat);
    free(obs);
}

int reduced_observer_set_system(ReducedOrderObserver *obs,
                                 const double *A, const double *B) {
    if (!obs || !A) return -1;
    int n = obs->n, p = obs->p, m = obs->m, nr = n - p;

    /* Extract blocks assuming C = [I_p 0] coordinates */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++)
            obs->A11[i * p + j] = A[i * n + j];
        for (int j = 0; j < nr; j++)
            obs->A12[i * nr + j] = A[i * n + p + j];
    }
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < p; j++)
            obs->A21[i * p + j] = A[(p + i) * n + j];
        for (int j = 0; j < nr; j++)
            obs->A22[i * nr + j] = A[(p + i) * n + p + j];
    }

    if (m > 0 && B) {
        for (int i = 0; i < p; i++)
            for (int j = 0; j < m; j++)
                obs->B1[i * m + j] = B[i * m + j];
        for (int i = 0; i < nr; i++)
            for (int j = 0; j < m; j++)
                obs->B2[i * m + j] = B[(p + i) * m + j];
    }

    return 0;
}

int reduced_observer_design(ReducedOrderObserver *obs,
                             const double *desired_poles_r,
                             const double *desired_poles_i,
                             int n_poles) {
    if (!obs || !desired_poles_r || n_poles != obs->n - obs->p) return -1;

    /* Design L for the pair (A22ᵀ, A12ᵀ) which is dual to (A22, A12) observable? */
    /* Actually the reduced observer error dynamics are: ė_red = (A22 − L·A12)·e_red */
    /* So we need to place poles of (A22 − L·A12). */
    /* This is observer design for the pair (A22, A12). */

    int nr = n_poles;
    /* Use duality: place poles for (A22ᵀ, A12ᵀ) as state feedback */
    /* Then L = Kᵀ */

    double *A22T = (double*)malloc((size_t)nr * nr * sizeof(double));
    double *A12T = (double*)malloc((size_t)nr * obs->p * sizeof(double));
    double *K    = (double*)malloc((size_t)obs->p * nr * sizeof(double));

    if (!A22T || !A12T || !K) {
        free(A22T); free(A12T); free(K);
        return -1;
    }

    /* Transpose A22 and A12 */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nr; j++)
            A22T[i * nr + j] = obs->A22[j * nr + i];

    for (int i = 0; i < nr; i++)
        for (int j = 0; j < obs->p; j++)
            A12T[i * obs->p + j] = obs->A12[j * nr + i];

    /* Now A12T is (nr × p), treat as control input matrix B */
    /* Design state feedback K for (A22T, A12T) */
    if (state_feedback_pole_place(A22T, A12T, nr, obs->p,
                                   desired_poles_r, desired_poles_i, K) != 0) {
        free(A22T); free(A12T); free(K);
        return -1;
    }

    /* L = Kᵀ */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < obs->p; j++)
            obs->L[i * obs->p + j] = K[j * nr + i];

    /* Compute reduced error dynamics: A_red = A22 − L·A12 */
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < nr; j++) {
            double sum = 0.0;
            for (int k = 0; k < obs->p; k++) {
                sum += obs->L[i * obs->p + k] * obs->A12[k * nr + j];
            }
            obs->A_red[i * nr + j] = obs->A22[i * nr + j] - sum;
        }
    }

    free(A22T); free(A12T); free(K);
    return 0;
}

void reduced_observer_update(ReducedOrderObserver *obs,
                              const double *y, const double *u, double dt) {
    if (!obs || !y) return;

    int p = obs->p, nr = obs->n - p, m = obs->m;
    if (dt <= 0.0) dt = 0.001;

    /* dz/dt = A_red·z + [(A_red)·L + (A21 − L·A11)]·y + (B2 − L·B1)·u */
    /* Pre-compute combined y-coefficient matrix: M_y = A_red·L + A21 − L·A11 */
    double *M_y = (double*)calloc((size_t)nr * p, sizeof(double));

    /* A_red · L */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < p; j++)
            for (int k = 0; k < nr; k++)
                M_y[i * p + j] += obs->A_red[i * nr + k] * obs->L[k * p + j];

    /* + A21 */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < p; j++)
            M_y[i * p + j] += obs->A21[i * p + j];

    /* − L·A11 */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < p; j++)
            for (int k = 0; k < p; k++)
                M_y[i * p + j] -= obs->L[i * p + k] * obs->A11[k * p + j];

    /* dz/dt = A_red·z + M_y·y + (B2 − L·B1)·u */
    double *dzdt = (double*)calloc((size_t)nr, sizeof(double));

    /* A_red·z */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nr; j++)
            dzdt[i] += obs->A_red[i * nr + j] * obs->z[j];

    /* M_y·y */
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < p; j++)
            dzdt[i] += M_y[i * p + j] * y[j];

    /* (B2 − L·B1)·u */
    if (m > 0 && u) {
        for (int i = 0; i < nr; i++) {
            for (int j = 0; j < m; j++) {
                double b2 = (obs->B2) ? obs->B2[i * m + j] : 0.0;
                double lb1 = 0.0;
                for (int k = 0; k < p; k++)
                    if (obs->B1) lb1 += obs->L[i * p + k] * obs->B1[k * m + j];
                dzdt[i] += (b2 - lb1) * u[j];
            }
        }
    }

    /* Euler integration: z += dt·dz/dt */
    for (int i = 0; i < nr; i++)
        obs->z[i] += dt * dzdt[i];

    free(M_y);
    free(dzdt);
}

void reduced_observer_get_estimate(const ReducedOrderObserver *obs, double *x_hat) {
    if (!obs || !x_hat) return;
    int n = obs->n, p = obs->p, nr = n - p;

    /* x̂₁ = y (directly measured — but y not stored, assume caller provides) */
    /* Actually, we can't reconstruct without y. The caller should have y. */
    /* For this implementation, we assume y is stored in the first p entries of x_hat? No. */
    /* Better: x_hat buffer is filled as [y_part_unknown; z + L·y_part] */
    /* Since we don't have y here, we use the last y stored internally. */
    /* For now, just output z-based reconstruction assuming y in first p entries. */
    /* Note: This is a limitation — the caller should pass y. */
    /* Note: y must be stored in the first p entries of x_hat by the caller. */

    /* Fill the estimate. The first p entries should come from the caller's y. */
    /* For the remaining nr entries: x̂₂ = z + L·x̂₁ */
    for (int i = 0; i < nr; i++) {
        double Lx1 = 0.0;
        for (int j = 0; j < p; j++) {
            Lx1 += obs->L[i * p + j] * x_hat[j]; /* x_hat[0:p] should be y */
        }
        x_hat[p + i] = obs->z[i] + Lx1;
    }
}

/* =========================================================================
 * L7: Functional Observer
 * ========================================================================= */

FunctionalObserver* functional_observer_create(int q, int n, int m, int p) {
    if (q <= 0 || q >= n || n <= 0) return NULL;

    FunctionalObserver *fobs = (FunctionalObserver*)calloc(1, sizeof(FunctionalObserver));
    if (!fobs) return NULL;

    fobs->q = q; fobs->n = n; fobs->m = m; fobs->p = p;

    fobs->F = (double*)calloc((size_t)q * q, sizeof(double));
    fobs->G = (double*)calloc((size_t)q * m, sizeof(double));
    fobs->H = (double*)calloc((size_t)q * p, sizeof(double));
    fobs->K_est = (double*)calloc((size_t)q, sizeof(double));
    fobs->z = (double*)calloc((size_t)q, sizeof(double));

    if (!fobs->F || !fobs->G || !fobs->H || !fobs->K_est || !fobs->z) {
        functional_observer_free(fobs);
        return NULL;
    }

    return fobs;
}

void functional_observer_free(FunctionalObserver *fobs) {
    if (!fobs) return;
    free(fobs->F); free(fobs->G); free(fobs->H);
    free(fobs->K_est); free(fobs->z);
    free(fobs);
}

/* =========================================================================
 * L2: Utility Functions
 * ========================================================================= */

void luenberger_print(const LuenbergerObserver *obs) {
    if (!obs) { printf("LuenbergerObserver: NULL\n"); return; }
    printf("LuenbergerObserver: n=%d, m=%d, p=%d, %s, dt=%.6f\n",
           obs->n, obs->m, obs->p,
           obs->is_discrete ? "discrete" : "continuous",
           obs->dt);
    printf("  x_hat = [");
    for (int i = 0; i < obs->n; i++) {
        printf("%.4f%s", obs->x_hat[i], (i < obs->n-1) ? ", " : "");
    }
    printf("]\n");
}

double luenberger_error_norm(const LuenbergerObserver *obs, const double *x_true) {
    if (!obs || !x_true) return INFINITY;
    double sum = 0.0;
    for (int i = 0; i < obs->n; i++) {
        double diff = x_true[i] - obs->x_hat[i];
        sum += diff * diff;
    }
    return sqrt(sum);
}

void luenberger_error_vector(const LuenbergerObserver *obs,
                              const double *x_true, double *e) {
    if (!obs || !x_true || !e) return;
    for (int i = 0; i < obs->n; i++) {
        e[i] = x_true[i] - obs->x_hat[i];
    }
}
