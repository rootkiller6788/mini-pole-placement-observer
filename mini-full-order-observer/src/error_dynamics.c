/**
 * @file error_dynamics.c
 * @brief Observer error dynamics — convergence, Lyapunov, robustness analysis
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Error dynamics matrix, error propagation via matrix exponential
 *   L2: Convergence bounds, settling time, overshoot, peak time
 *   L4: Lyapunov stability via quadratic Lyapunov functions
 *   L5: Error ellipsoid propagation, steady-state covariance,
 *       L2/Linf gains, settling time computation
 *   L8: Robust error dynamics under model uncertainty, mu analysis,
 *       observer gain margin
 *
 * Reference: Luenberger (1971), Khalil (2002), Zhou, Doyle & Glover (1996)
 *            Trefethen & Embree, Spectra and Pseudospectra (2005)
 */

#include "error_dynamics.h"
#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L1: Error Dynamics Matrix
 * ========================================================================= */

int error_dynamics_matrix(const Matrix *A, const Matrix *L,
                           const Matrix *C, Matrix *A_obs) {
    if (!A || !L || !C || !A_obs) return -1;
    int n = A->rows, p = C->rows;
    (void)p;
    if (!matrix_is_square(A) || L->rows != n || C->cols != n
        || A_obs->rows != n || A_obs->cols != n) return -1;

    Matrix *LC = matrix_create(n, n);
    if (!LC) return -1;
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);
    matrix_free(LC);
    return 0;
}

/* =========================================================================
 * L1: Error Propagation via Matrix Exponential
 * ========================================================================= */

int error_propagation(const Matrix *A_obs, const Vector *e0,
                       double t, Vector *e_t) {
    if (!A_obs || !e0 || !e_t) return -1;
    int n = A_obs->rows;
    if (!matrix_is_square(A_obs) || e0->size != n || e_t->size != n) return -1;

    /* e(t) = exp(A_obs * t) * e0
     * Use Pade approximation + scaling-and-squaring.
     * For simplicity: use series expansion for small t,
     * otherwise use eigenvalue decomposition.
     */

    if (t == 0.0) {
        vector_copy(e0, e_t);
        return 0;
    }

    /* Pade (1,1) approximation: exp(At) ≈ (I + At/2) / (I - At/2)
     * Better: Use truncated Taylor series with scaling */
    double norm = matrix_norm_inf(A_obs);
    double scale = 1.0;
    int s = 0;

    /* Find scaling factor: ||A*t / 2^s|| < 0.5 */
    while (norm * fabs(t) / scale > 0.5) {
        scale *= 2.0;
        s++;
    }

    double dt = t / scale;

    /* Taylor series: exp(A*dt) ≈ I + A*dt + (A*dt)^2/2 + (A*dt)^3/6 + ... */
    Matrix *exp_Adt = matrix_create_identity(n);
    Matrix *term = matrix_create_identity(n);
    Matrix *A_scaled = matrix_create(n, n);
    Matrix *temp = matrix_create(n, n);

    if (!exp_Adt || !term || !A_scaled || !temp) {
        matrix_free(exp_Adt); matrix_free(term);
        matrix_free(A_scaled); matrix_free(temp); return -1;
    }

    matrix_scale(A_obs, dt, A_scaled);

    for (int k = 1; k <= 12; k++) {
        matrix_multiply(term, A_scaled, temp);
        double *swap = term->data; term->data = temp->data; temp->data = swap;
        matrix_scale(term, 1.0 / (double)k, term);
        matrix_add(exp_Adt, term, exp_Adt);
    }

    /* Scale: exp(A*t) = exp(A*dt)^(2^s) */
    for (int i = 0; i < s; i++) {
        matrix_multiply(exp_Adt, exp_Adt, temp);
        memcpy(exp_Adt->data, temp->data, (size_t)(n * n) * sizeof(double));
    }

    matrix_vector_multiply(exp_Adt, e0, e_t);

    matrix_free(exp_Adt); matrix_free(term);
    matrix_free(A_scaled); matrix_free(temp);
    return 0;
}

/* =========================================================================
 * L2: Convergence Bound
 * ========================================================================= */

int error_convergence_bound(const Matrix *A_obs, double *alpha, double *M) {
    if (!A_obs || !alpha || !M || !matrix_is_square(A_obs)) return -1;

    Matrix *A_copy = matrix_create_copy(A_obs);
    if (!A_copy) return -1;

    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return -1; }

    /* alpha = -max Re(lambda_i) */
    double max_re = -1e10;
    for (int i = 0; i < er->n; i++) {
        if (er->values[i].real > max_re)
            max_re = er->values[i].real;
    }
    *alpha = -max_re;

    /* M = condition number of eigenvector matrix */
    /* For now, estimate M from ||A - A^T|| (non-normality measure) */
    Matrix *AT = matrix_create(A_obs->rows, A_obs->cols);
    matrix_transpose(A_obs, AT);
    Matrix *diff = matrix_create(A_obs->rows, A_obs->cols);
    matrix_subtract(A_obs, AT, diff);
    double nonnorm = matrix_norm_frobenius(diff) / (matrix_norm_frobenius(A_obs) + 1e-10);
    *M = 1.0 + nonnorm * 10.0; /* Heuristic bound */

    matrix_free(A_copy); matrix_free(AT); matrix_free(diff);
    eigen_result_free(er);
    return 0;
}

double error_settling_time(const Matrix *A_obs, double tol) {
    if (!A_obs || tol <= 0.0 || tol >= 1.0) return -1.0;

    double alpha, M;
    if (error_convergence_bound(A_obs, &alpha, &M) != 0) return -1.0;
    if (alpha <= 1e-10) return -1.0;

    /* t_s = -ln(tol / M) / alpha */
    double arg = tol / M;
    if (arg <= 0.0) arg = 1e-10;
    return -log(arg) / alpha;
}

double error_max_overshoot(const Matrix *A_obs) {
    if (!A_obs) return -1.0;
    double alpha, M;
    if (error_convergence_bound(A_obs, &alpha, &M) != 0) return -1.0;
    return M;
}

double error_peak_time(const Matrix *A_obs) {
    if (!A_obs || !matrix_is_square(A_obs)) return -1.0;

    Matrix *A_copy = matrix_create_copy(A_obs);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return -1.0; }

    /* Find dominant oscillatory mode */
    double max_ratio = 0.0;
    double peak_t = 0.0;
    for (int i = 0; i < er->n; i++) {
        double re = er->values[i].real;
        double im = fabs(er->values[i].imag);
        if (fabs(re) > 1e-10 && im > 1e-10) {
            double ratio = fabs(im / re);
            if (ratio > max_ratio) {
                max_ratio = ratio;
                peak_t = M_PI / im;
            }
        }
    }

    matrix_free(A_copy);
    eigen_result_free(er);
    return (max_ratio > 0.0) ? peak_t : 0.0;
}

/* =========================================================================
 * L4: Lyapunov Analysis
 * ========================================================================= */

int error_lyapunov_matrix(const Matrix *A_obs, const Matrix *Q, Matrix *P) {
    if (!A_obs || !Q || !P) return -1;
    int n = A_obs->rows;
    if (!matrix_is_square(A_obs) || Q->rows != n || Q->cols != n
        || P->rows != n || P->cols != n) return -1;

    /* Solve Lyapunov: A_obs^T * P + P * A_obs = -Q
     * Use iterative method: P_{k+1} = P_k + alpha * (A_obs^T*P_k + P_k*A_obs + Q)
     */

    Matrix *AT = matrix_create(n, n);
    matrix_transpose(A_obs, AT);

    /* Initialize P = I */
    matrix_fill(P, 0.0);
    for (int i = 0; i < n; i++) P->data[i * n + i] = 1.0;

    Matrix *ATP = matrix_create(n, n);
    Matrix *PA = matrix_create(n, n);
    Matrix *residual = matrix_create(n, n);
    Matrix *Qneg = matrix_create(n, n);

    if (!AT || !ATP || !PA || !residual || !Qneg) {
        matrix_free(AT); matrix_free(ATP); matrix_free(PA);
        matrix_free(residual); matrix_free(Qneg); return -1;
    }

    /* Qneg = -Q (we want ATP + PA + Q = 0, so residual = ATP + PA + Q) */

    for (int iter = 0; iter < 100; iter++) {
        matrix_multiply(AT, P, ATP);
        matrix_multiply(P, A_obs, PA);
        matrix_add(ATP, PA, residual);
        matrix_add(residual, Q, residual);

        double err = matrix_norm_frobenius(residual);
        if (err < 1e-10) break;

        /* P = P - 0.1 * residual */
        for (int i = 0; i < n * n; i++)
            P->data[i] -= 0.1 * residual->data[i];
    }

    matrix_free(AT); matrix_free(ATP); matrix_free(PA);
    matrix_free(residual); matrix_free(Qneg);
    return 0;
}

double error_lyapunov_value(const Matrix *P, const Vector *e) {
    if (!P || !e) return 0.0;
    int n = e->size;
    double val = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            val += e->data[i] * P->data[i * P->cols + j] * e->data[j];
    return val;
}

double error_lyapunov_derivative(const Matrix *Q, const Vector *e) {
    if (!Q || !e) return 0.0;
    int n = e->size;
    double val = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            val -= e->data[i] * Q->data[i * Q->cols + j] * e->data[j];
    return val;
}

int error_is_exponentially_stable(const Matrix *A_obs, double tol) {
    if (!A_obs) return -1;
    int n = A_obs->rows;

    Matrix *Q = matrix_create_identity(n);
    Matrix *P = matrix_create(n, n);
    if (!Q || !P) {
        matrix_free(Q); matrix_free(P); return -1;
    }

    if (error_lyapunov_matrix(A_obs, Q, P) != 0) {
        matrix_free(Q); matrix_free(P); return -1;
    }

    /* Check P > 0 via Cholesky attempt (diagonal elements must be positive) */
    int stable = 1;
    for (int i = 0; i < n && stable; i++)
        if (P->data[i * n + i] <= tol) stable = 0;

    matrix_free(Q); matrix_free(P);
    return stable;
}

/* =========================================================================
 * L5: Error Ellipsoid Propagation
 * ========================================================================= */

int error_ellipsoid_propagation(const Matrix *A_obs, const Matrix *W0,
                                 double t, Matrix *Wt) {
    if (!A_obs || !W0 || !Wt) return -1;
    int n = A_obs->rows;
    if (!matrix_is_square(A_obs) || W0->rows != n || W0->cols != n
        || Wt->rows != n || Wt->cols != n) return -1;

    /* W(t) = exp(A*t) * W0 * exp(A^T*t)
     * Compute via matrix exponential of the augmented system:
     * exp([A, 0; 0, -A^T] * t) = [exp(A*t), 0; 0, exp(-A^T*t)]
     * But simpler: compute exp(A*t), then Wt = exp(A*t) * W0 * exp(A*t)^T
     */
    Matrix *exp_At = matrix_create_identity(n);
    Matrix *exp_At_T = matrix_create(n, n);
    Matrix *temp = matrix_create(n, n);

    if (!exp_At || !exp_At_T || !temp) {
        matrix_free(exp_At); matrix_free(exp_At_T); matrix_free(temp);
        return -1;
    }

    /* Use Taylor series for exp(A*t) */
    double norm = matrix_norm_inf(A_obs);
    double scale = 1.0;
    int s = 0;
    while (norm * fabs(t) / scale > 0.5) { scale *= 2.0; s++; }
    double dt = t / scale;

    /* exp(A*dt) via Taylor */
    matrix_fill(exp_At, 0.0);
    for (int i = 0; i < n; i++) exp_At->data[i * n + i] = 1.0;

    Matrix *term = matrix_create_identity(n);
    Matrix *A_scaled = matrix_create(n, n);
    matrix_scale(A_obs, dt, A_scaled);

    for (int k = 1; k <= 12; k++) {
        matrix_multiply(term, A_scaled, temp);
        memcpy(term->data, temp->data, (size_t)(n*n) * sizeof(double));
        matrix_scale(term, 1.0 / (double)k, term);
        matrix_add(exp_At, term, exp_At);
    }

    for (int i = 0; i < s; i++) {
        matrix_multiply(exp_At, exp_At, temp);
        memcpy(exp_At->data, temp->data, (size_t)(n*n) * sizeof(double));
    }

    matrix_transpose(exp_At, exp_At_T);
    /* Wt = exp_At * W0 * exp_At_T */
    matrix_multiply(exp_At, W0, temp);
    matrix_multiply(temp, exp_At_T, Wt);

    matrix_free(exp_At); matrix_free(exp_At_T); matrix_free(temp);
    matrix_free(term); matrix_free(A_scaled);
    return 0;
}

int error_steady_state_covariance(const Matrix *A, const Matrix *C,
                                   const Matrix *L, const Matrix *Q_w,
                                   const Matrix *R_v, Matrix *P) {
    if (!A || !C || !L || !Q_w || !R_v || !P) return -1;
    int n = A->rows, p = C->rows;

    /* Solve: (A-LC)*P + P*(A-LC)^T + Q_w + L*R_v*L^T = 0
     * This is a Lyapunov equation in P.
     */
    Matrix *A_obs = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);

    /* Q_total = Q_w + L*R_v*L^T */
    Matrix *LRLT = matrix_create(n, n);
    Matrix *RLT = matrix_create(n, p);
    Matrix *LT = matrix_create(p, n);
    matrix_transpose(L, LT);
    matrix_multiply(L, R_v, RLT);
    matrix_multiply(RLT, LT, LRLT);

    Matrix *Q_total = matrix_create(n, n);
    matrix_add(Q_w, LRLT, Q_total);

    /* Solve Lyapunov */
    matrix_lyapunov_solve(A_obs, Q_total, P);

    matrix_free(A_obs); matrix_free(LC); matrix_free(LRLT);
    matrix_free(RLT); matrix_free(LT); matrix_free(Q_total);
    return 0;
}

/* =========================================================================
 * L5: Error Norm Trajectory and Gains
 * ========================================================================= */

int error_norm_trajectory(const Matrix *A_obs, const Vector *e0,
                           const Vector *t_span, Vector *error_norms) {
    if (!A_obs || !e0 || !t_span || !error_norms) return -1;
    int n_points = t_span->size;
    if (error_norms->size != n_points) return -1;

    Vector *e_t = vector_create(A_obs->rows);
    if (!e_t) return -1;

    for (int i = 0; i < n_points; i++) {
        error_propagation(A_obs, e0, t_span->data[i], e_t);
        error_norms->data[i] = vector_norm_l2(e_t);
    }

    vector_free(e_t);
    return 0;
}

double error_l2_gain(const Matrix *A_obs) {
    if (!A_obs || !matrix_is_square(A_obs)) return -1.0;
    int n = A_obs->rows;

    /* L2 gain = sqrt(trace(W_o)) where W_o solves A_obs^T*W_o + W_o*A_obs + I = 0 */
    Matrix *I = matrix_create_identity(n);
    Matrix *Wo = matrix_create(n, n);
    if (!I || !Wo) { matrix_free(I); matrix_free(Wo); return -1.0; }

    if (matrix_lyapunov_solve(A_obs, I, Wo) != 0) {
        matrix_free(I); matrix_free(Wo); return -1.0;
    }

    double lambda_max = 0.0;
    EigenResult *er = eigen_compute(Wo);
    if (er) {
        for (int i = 0; i < er->n; i++)
            if (er->values[i].real > lambda_max) lambda_max = er->values[i].real;
        eigen_result_free(er);
    }

    matrix_free(I); matrix_free(Wo);
    return sqrt(lambda_max);
}

double error_linf_gain(const Matrix *A_obs) {
    return error_max_overshoot(A_obs);
}

/* =========================================================================
 * L8: Robustness Analysis
 * ========================================================================= */

int error_robustness_analysis(const Matrix *A_obs, const Matrix *Delta_A,
                               const Matrix *x_true, double *error_sensitivity) {
    if (!A_obs || !Delta_A || !x_true || !error_sensitivity) return -1;
    int n = A_obs->rows, n_steps = x_true->rows;

    /* H_inf norm of (sI - A_obs)^{-1} gives worst-case sensitivity */
    *error_sensitivity = error_l2_gain(A_obs);

    /* Scale by Delta_A norm */
    *error_sensitivity *= matrix_norm_frobenius(Delta_A);

    /* Scale by max state magnitude */
    double max_x = 0.0;
    for (int i = 0; i < n_steps; i++)
        for (int j = 0; j < n; j++) {
            double v = fabs(x_true->data[i * n + j]);
            if (v > max_x) max_x = v;
        }
    *error_sensitivity *= max_x;

    return 0;
}

int error_structured_singular_value(const Matrix *A_obs, const Matrix *C,
                                     double *mu) {
    if (!A_obs || !C || !mu) return -1;

    /* mu bound: ||(sI - A_obs)^{-1} * C||_{H_inf}
     * Approximate by evaluating at key frequencies.
     */
    *mu = error_l2_gain(A_obs) * matrix_norm_frobenius(C);
    return 0;
}

int error_observer_gain_margin(const Matrix *A, const Matrix *C,
                                const Matrix *L, double *k_min, double *k_max) {
    if (!A || !C || !L || !k_min || !k_max) return -1;
    int n = A->rows;

    /* Binary search for gain margin:
     * Find [k_min, k_max] such that A - k*L*C is Hurwitz for k_min < k < k_max.
     */

    /* Test nominal */
    *k_min = 1.0;
    *k_max = 1.0;

    /* Search upward */
    double k = 1.0;
    int n_iter = 0;
    while (n_iter < 50) {
        k *= 2.0;
        Matrix *A_LC = matrix_create(n, n);
        Matrix *LC = matrix_create(n, n);
        matrix_multiply(L, C, LC);
        matrix_scale(LC, k, LC);
        matrix_subtract(A, LC, A_LC);

        if (!eigen_is_hurwitz(A_LC, 1e-8)) {
            k /= 2.0;
            break;
        }
        matrix_free(A_LC); matrix_free(LC);
        n_iter++;
    }
    *k_max = k;

    /* Search downward */
    k = 1.0;
    n_iter = 0;
    while (n_iter < 50) {
        k /= 2.0;
        Matrix *A_LC = matrix_create(n, n);
        Matrix *LC = matrix_create(n, n);
        matrix_multiply(L, C, LC);
        matrix_scale(LC, k, LC);
        matrix_subtract(A, LC, A_LC);

        if (!eigen_is_hurwitz(A_LC, 1e-8)) {
            k *= 2.0;
            break;
        }
        matrix_free(A_LC); matrix_free(LC);
        n_iter++;
    }
    *k_min = k;

    return 0;
}
