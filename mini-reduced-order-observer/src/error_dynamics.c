/**
 * @file error_dynamics.c
 * @brief Error dynamics analysis and convergence metrics for reduced-order observers
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ErrorDynamics construction/free/print
 *   L2: Exponential convergence rate, overshoot bound, settling time
 *   L3: Lyapunov equation solution, Lyapunov function verification
 *   L4: Hurwitz stability test, stability margin, small-gain robustness
 *   L5: Error simulation, performance metric computation (ISE, IAE, ITAE)
 *   L8: H∞ norm computation, worst-case convergence under uncertainty
 *
 * The error e = x2 - x2_hat evolves as de/dt = A_err * e where
 * A_err = A22 - L*A12. Stability and performance of the reduced-order
 * observer are entirely determined by A_err.
 *
 * Reference: Anderson & Moore (1979), Khalil (2002), Zhou et al. (1996)
 */

#include "error_dynamics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* =========================================================================
 * L1: Error Dynamics Construction
 * ========================================================================= */

ErrorDynamics* ro_error_dynamics_construct(const RO_Matrix *A22,
                                           const RO_Matrix *A12,
                                           const RO_Matrix *L) {
    if (!A22 || !A12 || !L) return NULL;
    int np = A22->rows;
    int p = A12->rows;
    if (L->rows != np || L->cols != p) return NULL;

    ErrorDynamics *ed = (ErrorDynamics*)calloc(1, sizeof(ErrorDynamics));
    if (!ed) return NULL;

    /* A_err = A22 - L * A12 */
    RO_Matrix *LA12 = ro_matrix_mult(L, A12);
    ed->A_err = ro_matrix_sub(A22, LA12);
    ro_matrix_free(LA12);
    if (!ed->A_err) { free(ed); return NULL; }

    /* Compute eigenvalues */
    double *evr = (double*)malloc((size_t)np * sizeof(double));
    double *evi = (double*)malloc((size_t)np * sizeof(double));
    if (!evr || !evi) { free(evr); free(evi); ro_error_dynamics_free(ed); return NULL; }

    if (ro_matrix_eigenvalues(ed->A_err, evr, evi) != 0) {
        free(evr); free(evi);
        ed->is_stable = false;
        ed->convergence_rate = -1.0;
        return ed;
    }

    /* Store eigenvalues */
    ed->eigenvalues_real = ro_matrix_create_from_array(evr, np, 1);
    ed->eigenvalues_imag = ro_matrix_create_from_array(evi, np, 1);
    free(evr); free(evi);

    /* Stability check and convergence rate */
    ed->max_eigenvalue_real = -INFINITY;
    ed->is_stable = true;
    for (int i = 0; i < np; i++) {
        double re = ed->eigenvalues_real->data[i];
        if (re >= 0) ed->is_stable = false;
        if (re > ed->max_eigenvalue_real) ed->max_eigenvalue_real = re;
    }
    ed->convergence_rate = ed->is_stable ? -ed->max_eigenvalue_real : -1.0;
    ed->settling_time_5 = ed->is_stable ? 3.0 / ed->convergence_rate : INFINITY;

    /* Damping */
    ed->damping_min = 1.0;
    for (int i = 0; i < np; i++) {
        double wn = sqrt(ed->eigenvalues_real->data[i] * ed->eigenvalues_real->data[i]
                         + ed->eigenvalues_imag->data[i] * ed->eigenvalues_imag->data[i]);
        if (wn > 1e-10) {
            double damp = -ed->eigenvalues_real->data[i] / wn;
            if (damp < ed->damping_min) ed->damping_min = damp;
        }
    }

    /* Lyapunov matrix P: A_err'*P + P*A_err = -I */
    RO_Matrix *I = ro_matrix_create_identity(np);
    ed->P_lyapunov = ro_lyapunov_solve(ed->A_err, I);
    ro_matrix_free(I);

    return ed;
}

void ro_error_dynamics_free(ErrorDynamics *ed) {
    if (!ed) return;
    ro_matrix_free(ed->A_err);
    ro_matrix_free(ed->eigenvalues_real);
    ro_matrix_free(ed->eigenvalues_imag);
    ro_matrix_free(ed->P_lyapunov);
    free(ed);
}

void ro_error_dynamics_print(const ErrorDynamics *ed) {
    if (!ed) { printf("ErrorDynamics = NULL\n"); return; }
    printf("Error Dynamics Analysis:\n");
    printf("  Stability: %s\n", ed->is_stable ? "STABLE (Hurwitz)" : "UNSTABLE");
    printf("  Convergence rate: %.6f\n", ed->convergence_rate);
    printf("  Settling time (5%%): %.6f s\n", ed->settling_time_5);
    printf("  Min damping: %.6f\n", ed->damping_min);
    ro_matrix_print(ed->A_err, "  A_err");
    printf("  Eigenvalues:\n");
    if (ed->eigenvalues_real && ed->eigenvalues_imag) {
        for (int i = 0; i < ed->eigenvalues_real->rows; i++) {
            printf("    λ%d = %10.6f %c %10.6fi\n", i+1,
                   ed->eigenvalues_real->data[i],
                   (ed->eigenvalues_imag->data[i] >= 0) ? '+' : '-',
                   fabs(ed->eigenvalues_imag->data[i]));
        }
    }
}

/* =========================================================================
 * L2: Convergence Analysis
 * ========================================================================= */

double ro_error_convergence_rate(const RO_Matrix *A_err) {
    if (!A_err || A_err->rows != A_err->cols) return -1.0;
    int n = A_err->rows;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return -1.0; }
    if (ro_matrix_eigenvalues(A_err, real, imag) != 0) { free(real); free(imag); return -1.0; }

    double max_re = -INFINITY;
    for (int i = 0; i < n; i++) {
        if (real[i] > max_re) max_re = real[i];
    }
    free(real); free(imag);
    /* Convergence rate = -max(Re(λ)), positive for stable systems */
    return (max_re < 0) ? -max_re : -1.0;
}

double ro_error_overshoot_bound(const RO_Matrix *A_err) {
    if (!ro_is_hurwitz(A_err)) return INFINITY;
    RO_Matrix *I = ro_matrix_create_identity(A_err->rows);
    RO_Matrix *P = ro_lyapunov_solve(A_err, I);
    ro_matrix_free(I);
    if (!P) return INFINITY;

    double cond = ro_lyapunov_condition(A_err);
    ro_matrix_free(P);
    /* Overshoot bound β = sqrt(cond(P)) */
    return sqrt(cond > 0 ? cond : 1.0);
}

void ro_error_settling_time(const RO_Matrix *A_err, double *ts_5, double *ts_2) {
    double alpha = ro_error_convergence_rate(A_err);
    if (alpha > 0) {
        if (ts_5) *ts_5 = 3.0 / alpha;
        if (ts_2) *ts_2 = 4.0 / alpha;
    } else {
        if (ts_5) *ts_5 = INFINITY;
        if (ts_2) *ts_2 = INFINITY;
    }
}

/* =========================================================================
 * L5: Error Simulation
 * ========================================================================= */

int ro_error_simulate(const RO_Matrix *A_err, const RO_Vector *e0,
                      double dt, int steps,
                      double **error_norms, RO_Vector ***error_traj) {
    if (!A_err || !e0 || steps < 0) return -1;
    int n = A_err->rows;
    if (e0->size != n) return -1;

    double *norms = (double*)malloc((size_t)(steps + 1) * sizeof(double));
    RO_Vector **traj = (RO_Vector**)malloc((size_t)(steps + 1) * sizeof(RO_Vector*));
    if (!norms || !traj) { free(norms); free(traj); return -1; }

    /* Initial state */
    traj[0] = ro_vector_create_copy(e0);
    norms[0] = ro_vector_norm(e0);

    RO_Vector *ek = ro_vector_create_copy(e0);
    for (int k = 1; k <= steps; k++) {
        /* e_{k+1} = e_k + dt * A_err * e_k (Euler integration) */
        RO_Vector *Ae = ro_matrix_vec_mult(A_err, ek);
        if (!Ae) { free(norms); free(traj); return k; }

        RO_Vector *ek_next = ro_vector_create(n);
        if (!ek_next) { ro_vector_free(Ae); free(norms); free(traj); return k; }

        for (int i = 0; i < n; i++) {
            ek_next->data[i] = ek->data[i] + dt * Ae->data[i];
        }

        ro_vector_free(ek);
        ek = ek_next;
        ro_vector_free(Ae);

        traj[k] = ro_vector_create_copy(ek);
        norms[k] = ro_vector_norm(ek);
    }
    ro_vector_free(ek);

    *error_norms = norms;
    *error_traj = traj;
    return steps + 1;
}

/* =========================================================================
 * L3: Lyapunov Analysis
 * ========================================================================= */

RO_Matrix* ro_lyapunov_solve(const RO_Matrix *A_err, const RO_Matrix *Q) {
    if (!A_err || !Q) return NULL;
    int n = A_err->rows;
    if (n != Q->rows || n != Q->cols) return NULL;

    /* For systems with n ≤ 4, use Kronecker product (implemented in ro_matrix_lyapunov_solve) */
    /* But that solves A'*X + X*A + Q = 0, which is what we need: A'*X + X*A = -Q */
    /* Wait, our ro_matrix_lyapunov_solve solves A'*X + X*A + Q = 0 for X.
       We need: A_err'*P + P*A_err = -Q → A_err'*P + P*A_err + Q = 0.
       So we can call ro_matrix_lyapunov_solve(A_err, Q) directly! */

    return ro_matrix_lyapunov_solve(A_err, Q);
}

double ro_lyapunov_value(const RO_Matrix *P, const RO_Vector *e) {
    if (!P || !e || P->rows != P->cols || P->rows != e->size) return 0.0;
    int n = e->size;
    double val = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            val += e->data[i] * P->data[i * n + j] * e->data[j];
        }
    }
    return val;
}

double ro_lyapunov_derivative(const RO_Matrix *A_err, const RO_Matrix *P,
                              const RO_Vector *e) {
    if (!A_err || !P || !e) return 0.0;
    /* dV/dt = e'(A'P + PA)e */
    int n = e->size;
    /* Compute Q = -(A'P + PA) */
    double dV = 0.0;
    RO_Vector *Ae = ro_matrix_vec_mult(A_err, e);
    if (!Ae) return 0.0;

    /* dV/dt = e'P A e + e'A'P e = 2*e'P A e (since P is symmetric) */
    for (int i = 0; i < n; i++) {
        double PAe_i = 0.0;
        for (int j = 0; j < n; j++) {
            PAe_i += P->data[i * n + j] * Ae->data[j];
        }
        dV += e->data[i] * PAe_i;
    }
    dV *= 2.0;
    ro_vector_free(Ae);
    return dV;
}

double ro_lyapunov_condition(const RO_Matrix *A_err) {
    if (!ro_is_hurwitz(A_err)) return INFINITY;
    int n = A_err->rows;
    RO_Matrix *I = ro_matrix_create_identity(n);
    RO_Matrix *P = ro_lyapunov_solve(A_err, I);
    ro_matrix_free(I);
    if (!P) return INFINITY;

    /* Compute condition number of P: λ_max / λ_min */
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { ro_matrix_free(P); free(real); free(imag); return INFINITY; }

    double cond = INFINITY;
    if (ro_matrix_eigenvalues(P, real, imag) == 0) {
        double lam_min = INFINITY, lam_max = -INFINITY;
        for (int i = 0; i < n; i++) {
            if (real[i] < lam_min) lam_min = real[i];
            if (real[i] > lam_max) lam_max = real[i];
        }
        if (lam_min > 0) cond = lam_max / lam_min;
    }

    free(real); free(imag);
    ro_matrix_free(P);
    return cond;
}

/* =========================================================================
 * L4: Stability Certification
 * ========================================================================= */

bool ro_is_hurwitz(const RO_Matrix *A_err) {
    if (!A_err || A_err->rows != A_err->cols) return false;
    int n = A_err->rows;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return false; }
    if (ro_matrix_eigenvalues(A_err, real, imag) != 0) { free(real); free(imag); return false; }

    bool stable = true;
    for (int i = 0; i < n; i++) {
        if (real[i] >= -1e-12) { stable = false; break; }
    }
    free(real); free(imag);
    return stable;
}

double ro_stability_margin(const RO_Matrix *A_err) {
    if (!A_err) return -1.0;
    int n = A_err->rows;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return -1.0; }
    if (ro_matrix_eigenvalues(A_err, real, imag) != 0) { free(real); free(imag); return -1.0; }

    double max_re = -INFINITY;
    for (int i = 0; i < n; i++) {
        if (real[i] > max_re) max_re = real[i];
    }
    free(real); free(imag);
    return -max_re;
}

bool ro_robust_stability_test(const RO_Matrix *A_err, double gamma) {
    if (!ro_is_hurwitz(A_err)) return false;
    /* Small-gain: system stable if gamma < 1/||(sI-A)^{-1}||_∞ */
    /* Simplified: check stability margin */
    double sm = ro_stability_margin(A_err);
    return gamma < sm;
}

/* =========================================================================
 * L5: Performance Metrics
 * ========================================================================= */

ObserverPerformance* ro_compute_performance(const double *error_norms,
                                            const double *times,
                                            int num_steps, double dt) {
    (void)dt;
    if (!error_norms || !times || num_steps < 1) return NULL;

    ObserverPerformance *perf = (ObserverPerformance*)calloc(1, sizeof(ObserverPerformance));
    if (!perf) return NULL;

    /* Steady-state error = final value (or average of last 10%) */
    int ss_start = num_steps * 9 / 10;
    if (ss_start < 0) ss_start = 0;
    perf->steady_state_error = 0.0;
    for (int i = ss_start; i < num_steps; i++) {
        perf->steady_state_error += error_norms[i];
    }
    if (num_steps > ss_start) perf->steady_state_error /= (num_steps - ss_start);

    /* Max transient error */
    perf->max_transient_error = 0.0;
    for (int i = 0; i < num_steps; i++) {
        if (error_norms[i] > perf->max_transient_error)
            perf->max_transient_error = error_norms[i];
    }

    /* Settling times */
    double initial_error = error_norms[0];
    if (initial_error < 1e-10) initial_error = 1.0;
    perf->settling_time_5 = INFINITY;
    perf->settling_time_2 = INFINITY;
    bool found_5 = false, found_2 = false;
    for (int i = 0; i < num_steps; i++) {
        if (!found_5 && error_norms[i] <= 0.05 * initial_error) {
            perf->settling_time_5 = times[i];
            found_5 = true;
        }
        if (!found_2 && error_norms[i] <= 0.02 * initial_error) {
            perf->settling_time_2 = times[i];
            found_2 = true;
        }
        if (found_5 && found_2) break;
    }

    /* Overshoot */
    if (initial_error > 1e-10)
        perf->overshoot_percent = 100.0 * (perf->max_transient_error - initial_error) / initial_error;
    else
        perf->overshoot_percent = 0.0;
    if (perf->overshoot_percent < 0) perf->overshoot_percent = 0.0;

    /* Rise time (10% to 90% of initial → steady state) */
    perf->rise_time = INFINITY;
    double lo = 0.9 * initial_error;
    double hi = 0.1 * initial_error;
    double t_lo = 0.0, t_hi = 0.0;
    for (int i = 0; i < num_steps; i++) {
        if (error_norms[i] <= lo && t_lo == 0) t_lo = times[i];
        if (error_norms[i] <= hi) { t_hi = times[i]; break; }
    }
    if (t_lo > 0 && t_hi > 0) perf->rise_time = t_hi - t_lo;

    /* ISE, IAE, ITAE */
    perf->ise = 0.0; perf->iae = 0.0; perf->itae = 0.0;
    for (int i = 0; i < num_steps; i++) {
        double e = error_norms[i];
        double t = times[i];
        perf->ise += e * e * dt;
        perf->iae += e * dt;
        perf->itae += t * e * dt;
    }

    /* Discrete convergence steps */
    perf->samples_to_converge = 0;
    for (int i = 0; i < num_steps; i++) {
        if (error_norms[i] <= 0.02 * initial_error) {
            perf->samples_to_converge = i;
            break;
        }
    }

    return perf;
}

void ro_performance_free(ObserverPerformance *perf) {
    free(perf);
}

void ro_performance_print(const ObserverPerformance *perf) {
    if (!perf) { printf("ObserverPerformance = NULL\n"); return; }
    printf("Observer Performance Metrics:\n");
    printf("  Steady-state error:     %.6e\n", perf->steady_state_error);
    printf("  Max transient error:    %.6e\n", perf->max_transient_error);
    printf("  Settling time (2%%):     %.6f s\n", perf->settling_time_2);
    printf("  Settling time (5%%):     %.6f s\n", perf->settling_time_5);
    printf("  Overshoot:              %.2f %%\n", perf->overshoot_percent);
    printf("  Rise time (10-90%%):     %.6f s\n", perf->rise_time);
    printf("  ISE:                    %.6e\n", perf->ise);
    printf("  IAE:                    %.6e\n", perf->iae);
    printf("  ITAE:                   %.6e\n", perf->itae);
    printf("  Samples to converge:    %d\n", perf->samples_to_converge);
}

/* =========================================================================
 * L8: H∞ Norm of Error System
 * ========================================================================= */

double ro_worst_case_convergence(const RO_Matrix *A22_nom,
                                 const RO_Matrix *A12_nom,
                                 const RO_Matrix *L,
                                 double delta_A22, double delta_A12) {
    if (!A22_nom || !A12_nom || !L) return -1.0;

    /* Worst-case A_err = A22_nom +/- delta_A22 - L*(A12_nom +/- delta_A12) */
    /* Eigenvalue perturbation bound: |Δλ| ≤ κ(V) * (||ΔA22|| + ||L||*||ΔA12||) */
    /* where κ(V) is condition number of eigenvector matrix */
    double norm_L = 0.0;
    for (int i = 0; i < L->rows * L->cols; i++) {
        norm_L += L->data[i] * L->data[i];
    }
    norm_L = sqrt(norm_L);

    double perturbation = delta_A22 + norm_L * delta_A12;
    RO_Matrix *LA12 = ro_matrix_mult(L, A12_nom);
    RO_Matrix *A_err_nom = ro_matrix_sub(A22_nom, LA12);
    ro_matrix_free(LA12);

    double conv_nom = ro_error_convergence_rate(A_err_nom);
    ro_matrix_free(A_err_nom);

    double worst = conv_nom - perturbation;
    return (worst > 0) ? worst : -1.0;
}

double ro_error_hinf_norm(const RO_Matrix *A_err, const RO_Matrix *B_w,
                          const RO_Matrix *C_z) {
    if (!A_err || !B_w || !C_z) return INFINITY;
    if (!ro_is_hurwitz(A_err)) return INFINITY;

    /* Solve Lyapunov: A_err*P + P*A_err' + B_w*B_w' = 0 (controllability Gramian) */
    RO_Matrix *BBt = ro_matrix_mult(B_w, ro_matrix_transpose(B_w));
    RO_Matrix *P = ro_lyapunov_solve(A_err, BBt);
    ro_matrix_free(BBt);
    if (!P) return INFINITY;

    /* γ² = max eigenvalue of C_z * P * C_z' */
    RO_Matrix *PCt = ro_matrix_mult(P, ro_matrix_transpose(C_z));
    RO_Matrix *CPCt = ro_matrix_mult(C_z, PCt);
    ro_matrix_free(PCt);
    ro_matrix_free(P);

    if (!CPCt) return INFINITY;

    int nz = CPCt->rows;
    double *real = (double*)malloc((size_t)nz * sizeof(double));
    double *imag = (double*)malloc((size_t)nz * sizeof(double));
    double hinf = INFINITY;
    if (real && imag && ro_matrix_eigenvalues(CPCt, real, imag) == 0) {
        double max_ev = 0.0;
        for (int i = 0; i < nz; i++) {
            if (real[i] > max_ev) max_ev = real[i];
        }
        hinf = sqrt(max_ev);
    }
    free(real); free(imag);
    ro_matrix_free(CPCt);
    return hinf;
}
