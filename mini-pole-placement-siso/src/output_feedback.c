/**
 * @file output_feedback.c
 * Observer-Based Output Feedback Control.
 * Implements the separation principle.
 * Knowledge: L2 (separation principle), L7 (applications)
 */
#include "pole_placement.h"
#include "observer.h"
#include "matrix_utils.h"
#include <string.h>
#include <stdio.h>
#include <float.h>
#include <math.h>

typedef struct {
    double *K;
    full_order_observer_t observer;
    double *A_cl;
    int n;
    bool is_valid;
} observer_based_controller_t;

int observer_based_controller_init(
    const double *A, const double *B, const double *C, int n,
    const double *K, const double *L,
    observer_based_controller_t *ctrl)
{
    if (!A || !B || !C || !K || !L || !ctrl || n <= 0) return -1;
    ctrl->K = (double*)calloc((size_t)n, sizeof(double));
    ctrl->A_cl = (double*)calloc((size_t)(2*n * 2*n), sizeof(double));
    if (!ctrl->K || !ctrl->A_cl) {
        free(ctrl->K); free(ctrl->A_cl); return -1;
    }
    memcpy(ctrl->K, K, (size_t)n * sizeof(double));
    ctrl->n = n;
    ctrl->observer = full_order_observer_alloc(n);
    if (ctrl->observer.n != n) {
        free(ctrl->K); free(ctrl->A_cl); return -1;
    }
    full_order_observer_init(A, B, C, n, L, &ctrl->observer);
    int n2 = 2 * n;
    memset(ctrl->A_cl, 0, (size_t)(n2 * n2) * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ctrl->A_cl[i * n2 + j] = A[i * n + j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ctrl->A_cl[i * n2 + (n + j)] = -B[i] * K[j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ctrl->A_cl[(n + i) * n2 + j] = L[i] * C[j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ctrl->A_cl[(n + i) * n2 + (n + j)] =
                A[i*n+j] - B[i]*K[j] - L[i]*C[j];
    ctrl->is_valid = true;
    return 0;
}

int verify_separation_principle(
    const observer_based_controller_t *ctrl, double tolerance)
{
    if (!ctrl || !ctrl->is_valid) return -1;
    int n = ctrl->n, n2 = 2 * n;

    double *e1r = (double*)calloc((size_t)n2, sizeof(double));
    double *e1i = (double*)calloc((size_t)n2, sizeof(double));
    double *e2r = (double*)calloc((size_t)n, sizeof(double));
    double *e2i = (double*)calloc((size_t)n, sizeof(double));
    double *e3r = (double*)calloc((size_t)n, sizeof(double));
    double *e3i = (double*)calloc((size_t)n, sizeof(double));

    if (!e1r || !e2r || !e3r) {
        free(e1r); free(e1i); free(e2r); free(e2i); free(e3r); free(e3i);
        return -1;
    }

    mat_eigen_qr(ctrl->A_cl, n2, e1r, e1i, 1000, 1e-12);

    double *ABK = (double*)calloc((size_t)n * n, sizeof(double));
    if (ABK) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                ABK[i*n+j] = ctrl->observer.A[i*n+j]
                           - ctrl->observer.B[i] * ctrl->K[j];
        mat_eigen_qr(ABK, n, e2r, e2i, 500, 1e-12);
        free(ABK);
    }

    mat_eigen_qr(ctrl->observer.A_obs, n, e3r, e3i, 500, 1e-12);

    int matched = 0;
    for (int i = 0; i < n2; i++) {
        int found = 0;
        for (int j = 0; j < n && !found; j++) {
            double dr = e1r[i] - e2r[j], di = e1i[i] - e2i[j];
            if (sqrt(dr*dr + di*di) < tolerance * (1.0 + fabs(e2r[j])))
                found = 1;
        }
        for (int j = 0; j < n && !found; j++) {
            double dr = e1r[i] - e3r[j], di = e1i[i] - e3i[j];
            if (sqrt(dr*dr + di*di) < tolerance * (1.0 + fabs(e3r[j])))
                found = 1;
        }
        if (found) matched++;
    }

    free(e1r); free(e1i); free(e2r); free(e2i); free(e3r); free(e3i);
    return (matched == n2) ? 0 : -1;
}

int observer_based_control_step(
    observer_based_controller_t *ctrl,
    const double *y, double y_ref, double *u_out, double dt)
{
    if (!ctrl || !ctrl->is_valid || !y || !u_out || dt <= 0.0) return -1;
    double u_prev = 0.0;
    full_order_observer_update(&ctrl->observer, &u_prev, y, dt);
    double Kx = 0.0;
    for (int j = 0; j < ctrl->n; j++)
        Kx += ctrl->K[j] * ctrl->observer.x_hat[j];
    *u_out = -Kx + y_ref;
    return 0;
}

void observer_based_controller_free(observer_based_controller_t *ctrl)
{
    if (!ctrl) return;
    free(ctrl->K);
    free(ctrl->A_cl);
    full_order_observer_free(&ctrl->observer);
    ctrl->n = 0;
    ctrl->is_valid = false;
}

int dc_feedforward_gain(const double *A, const double *B, const double *C,
                         const double *K, int n, double *N)
{
    if (!A || !B || !C || !K || !N || n <= 0) return -1;
    double *Acl = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Acl) return -1;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Acl[i*n+j] = A[i*n+j] - B[i] * K[j];
    double *Ainv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Ainv) { free(Acl); return -1; }
    if (mat_inv(Acl, Ainv, n) != 0) { free(Ainv); free(Acl); return -1; }
    double y_ss = 0.0;
    for (int i = 0; i < n; i++) {
        double s = 0.0;
        for (int j = 0; j < n; j++) s -= Ainv[i*n+j] * B[j];
        y_ss += C[i] * s;
    }
    *N = (fabs(y_ss) > 1e-12) ? 1.0 / y_ss : 0.0;
    free(Ainv); free(Acl);
    return 0;
}

int simulate_observer_control(
    observer_based_controller_t *ctrl,
    const double *A, const double *B, const double *C, int n,
    double *x, double y_ref, int Nsteps, double dt,
    double *y_history, double *u_history)
{
    if (!ctrl || !A || !B || !C || !x || n <= 0 || Nsteps <= 0 || dt <= 0.0)
        return -1;
    for (int step = 0; step < Nsteps; step++) {
        double y = 0.0, u = 0.0;
        for (int j = 0; j < n; j++) y += C[j] * x[j];
        observer_based_control_step(ctrl, &y, y_ref, &u, dt);
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += A[i*n+j] * x[j];
            x[i] += dt * (s + B[i] * u);
        }
        if (y_history) y_history[step] = y;
        if (u_history) u_history[step] = u;
    }
    return 0;
}
