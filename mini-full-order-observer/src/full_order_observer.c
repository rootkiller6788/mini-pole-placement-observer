/**
 * @file full_order_observer.c
 * @brief Full-order Luenberger observer — lifecycle, dynamics, simulation
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Observer create/free/set, observer state management
 *   L2: Observer convergence check, convergence rate, time constant
 *   L3: Observer dynamics computation, observer transfer function analysis
 *   L5: Forward Euler step, RK4 step, observer simulation, pole verification
 *   L6: Observer configuration printing, canonical form analysis
 *
 * Reference: Luenberger (1964, 1971), Ogata (2010), Chen (2012)
 */

#include "full_order_observer.h"
#include "observer_gain.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L1: Full-Order Observer Lifecycle
 * ========================================================================= */

FullOrderObserver *full_observer_create(int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0) return NULL;
    FullOrderObserver *obs = (FullOrderObserver *)malloc(sizeof(FullOrderObserver));
    if (!obs) return NULL;

    obs->A = matrix_create(n, n);
    obs->B = matrix_create(n, m);
    obs->C = matrix_create(p, n);
    obs->L = matrix_create(n, p);
    obs->A_obs = matrix_create(n, n);
    obs->n = n;
    obs->m = m;
    obs->p = p;

    if (!obs->A || !obs->B || !obs->C || !obs->L || !obs->A_obs) {
        full_observer_free(obs);
        return NULL;
    }
    return obs;
}

void full_observer_free(FullOrderObserver *obs) {
    if (!obs) return;
    matrix_free(obs->A);
    matrix_free(obs->B);
    matrix_free(obs->C);
    matrix_free(obs->L);
    matrix_free(obs->A_obs);
    free(obs);
}

int full_observer_set_system(FullOrderObserver *obs,
                              const double *A_data, const double *B_data,
                              const double *C_data) {
    if (!obs || !A_data || !B_data || !C_data) return -1;
    int n = obs->n, m = obs->m, p = obs->p;

    for (int i = 0; i < n * n; i++) obs->A->data[i] = A_data[i];
    for (int i = 0; i < n * m; i++) obs->B->data[i] = B_data[i];
    for (int i = 0; i < p * n; i++) obs->C->data[i] = C_data[i];
    return 0;
}

int full_observer_set_gain(FullOrderObserver *obs, const double *L_data) {
    if (!obs || !L_data) return -1;
    int n = obs->n, p = obs->p;
    for (int i = 0; i < n * p; i++) obs->L->data[i] = L_data[i];
    return 0;
}

int full_observer_compute_error_dynamics(FullOrderObserver *obs) {
    if (!obs) return -1;
    Matrix *LC = matrix_create(obs->n, obs->n);
    if (!LC) return -1;
    matrix_multiply(obs->L, obs->C, LC);
    matrix_subtract(obs->A, LC, obs->A_obs);
    matrix_free(LC);
    return 0;
}

/* =========================================================================
 * L1: Observer State Lifecycle
 * ========================================================================= */

ObserverState *observer_state_create(int n, int p) {
    if (n <= 0 || p <= 0) return NULL;
    ObserverState *st = (ObserverState *)malloc(sizeof(ObserverState));
    if (!st) return NULL;

    st->x_hat = vector_create(n);
    st->y_hat = vector_create(p);
    st->residual = vector_create(p);
    st->x_err = vector_create(n);
    st->t = 0.0;

    if (!st->x_hat || !st->y_hat || !st->residual || !st->x_err) {
        observer_state_free(st);
        return NULL;
    }
    return st;
}

void observer_state_free(ObserverState *st) {
    if (!st) return;
    vector_free(st->x_hat);
    vector_free(st->y_hat);
    vector_free(st->residual);
    vector_free(st->x_err);
    free(st);
}

void observer_state_reset(ObserverState *st) {
    if (!st) return;
    vector_zero(st->x_hat);
    vector_zero(st->y_hat);
    vector_zero(st->residual);
    vector_zero(st->x_err);
    st->t = 0.0;
}

int observer_state_set_initial(ObserverState *st, const double *x0_data) {
    if (!st || !x0_data) return -1;
    for (int i = 0; i < st->x_hat->size; i++)
        st->x_hat->data[i] = x0_data[i];
    return 0;
}

/* =========================================================================
 * L5: Observer DSP Operations
 * ========================================================================= */

int observer_compute_output_estimate(const FullOrderObserver *obs,
                                      const ObserverState *st) {
    if (!obs || !st) return -1;
    return matrix_vector_multiply(obs->C, st->x_hat, st->y_hat);
}

int observer_compute_residual(const FullOrderObserver *obs,
                               ObserverState *st, const Vector *y_measured) {
    if (!obs || !st || !y_measured) return -1;
    observer_compute_output_estimate(obs, st);
    return vector_subtract(y_measured, st->y_hat, st->residual);
}

/* =========================================================================
 * L5: Observer Derivative (Right-Hand Side of ODE)
 * ========================================================================= */

int observer_derivative(const FullOrderObserver *obs,
                         const Vector *x_hat, const Vector *u,
                         const Vector *y_measured, Vector *dx_hat) {
    if (!obs || !x_hat || !u || !y_measured || !dx_hat) return -1;
    int n = obs->n, m = obs->m, p = obs->p;
    (void)m;

    /* dx_hat = A * x_hat */
    matrix_vector_multiply(obs->A, x_hat, dx_hat);

    /* dx_hat += B * u */
    Vector *Bu = vector_create(n);
    if (!Bu) return -1;
    matrix_vector_multiply(obs->B, u, Bu);
    vector_add(dx_hat, Bu, dx_hat);
    vector_free(Bu);

    /* Compute residual: r = y - C * x_hat */
    Vector *Cx = vector_create(p);
    Vector *r = vector_create(p);
    if (!Cx || !r) {
        vector_free(Cx); vector_free(r); return -1;
    }
    matrix_vector_multiply(obs->C, x_hat, Cx);
    vector_subtract(y_measured, Cx, r);

    /* dx_hat += L * r */
    Vector *Lr = vector_create(n);
    if (!Lr) {
        vector_free(Cx); vector_free(r); return -1;
    }
    matrix_vector_multiply(obs->L, r, Lr);
    vector_add(dx_hat, Lr, dx_hat);

    vector_free(Cx); vector_free(r); vector_free(Lr);
    return 0;
}

/* =========================================================================
 * L5: Euler Integration Step
 * ========================================================================= */

int observer_step_euler(FullOrderObserver *obs, ObserverState *st,
                         const Vector *u, const Vector *y_measured, double dt) {
    if (!obs || !st || !u || !y_measured) return -1;
    if (dt <= 0.0) return -1;

    Vector *dx_hat = vector_create(obs->n);
    if (!dx_hat) return -1;

    if (observer_derivative(obs, st->x_hat, u, y_measured, dx_hat) != 0) {
        vector_free(dx_hat); return -1;
    }

    /* x_hat(k+1) = x_hat(k) + dt * dx_hat */
    for (int i = 0; i < obs->n; i++)
        st->x_hat->data[i] += dt * dx_hat->data[i];

    st->t += dt;
    vector_free(dx_hat);
    return 0;
}

/* =========================================================================
 * L5: RK4 Integration Step
 * ========================================================================= */

int observer_step_rk4(FullOrderObserver *obs, ObserverState *st,
                       const Vector *u, const Vector *y_measured, double dt) {
    if (!obs || !st || !u || !y_measured) return -1;
    if (dt <= 0.0) return -1;

    int n = obs->n;

    /* k1 = f(t, x_hat) */
    Vector *k1 = vector_create(n);
    Vector *k2 = vector_create(n);
    Vector *k3 = vector_create(n);
    Vector *k4 = vector_create(n);
    Vector *x_temp = vector_create(n);
    Vector *y_temp = vector_create(obs->p);

    if (!k1 || !k2 || !k3 || !k4 || !x_temp || !y_temp) {
        vector_free(k1); vector_free(k2); vector_free(k3);
        vector_free(k4); vector_free(x_temp); vector_free(y_temp);
        return -1;
    }

    /* k1 */
    observer_derivative(obs, st->x_hat, u, y_measured, k1);

    /* k2: x_temp = x_hat + dt/2 * k1 */
    for (int i = 0; i < n; i++) x_temp->data[i] = st->x_hat->data[i] + 0.5 * dt * k1->data[i];
    observer_derivative(obs, x_temp, u, y_measured, k2);

    /* k3 */
    for (int i = 0; i < n; i++) x_temp->data[i] = st->x_hat->data[i] + 0.5 * dt * k2->data[i];
    observer_derivative(obs, x_temp, u, y_measured, k3);

    /* k4 */
    for (int i = 0; i < n; i++) x_temp->data[i] = st->x_hat->data[i] + dt * k3->data[i];
    observer_derivative(obs, x_temp, u, y_measured, k4);

    /* x_hat += dt/6 * (k1 + 2*k2 + 2*k3 + k4) */
    for (int i = 0; i < n; i++)
        st->x_hat->data[i] += (dt / 6.0) * (k1->data[i] + 2.0 * k2->data[i]
                                             + 2.0 * k3->data[i] + k4->data[i]);
    st->t += dt;

    vector_free(k1); vector_free(k2); vector_free(k3);
    vector_free(k4); vector_free(x_temp); vector_free(y_temp);
    return 0;
}

/* =========================================================================
 * L2: Convergence and Stability
 * ========================================================================= */

int observer_is_stable(const FullOrderObserver *obs, double tol) {
    if (!obs) return 0;
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_copy) return -1;
    int stable = eigen_is_hurwitz(A_obs_copy, tol);
    matrix_free(A_obs_copy);
    return stable;
}

double observer_convergence_rate(const FullOrderObserver *obs) {
    if (!obs) return 0.0;
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_copy) return 0.0;
    double alpha = -eigen_spectral_abscissa(A_obs_copy);
    matrix_free(A_obs_copy);
    return alpha;
}

double observer_time_constant(const FullOrderObserver *obs) {
    double alpha = observer_convergence_rate(obs);
    return (alpha > 1e-10) ? (1.0 / alpha) : -1.0;
}

int observer_compute_error(const Vector *x_true, const ObserverState *st) {
    if (!x_true || !st) return -1;
    return vector_subtract(x_true, st->x_hat, st->x_err);
}

double observer_error_norm(const Vector *x_true, const ObserverState *st) {
    if (!x_true || !st) return -1.0;
    observer_compute_error(x_true, st);
    return vector_norm_l2(st->x_err);
}

/* =========================================================================
 * L5: Observer Simulation over Time Interval
 * ========================================================================= */

int observer_simulate(FullOrderObserver *obs, ObserverState *st,
                       double t0, double tf, double dt,
                       Vector *(*u_func)(double t, void *ctx), void *u_ctx,
                       Vector *(*y_func)(double t, void *ctx), void *y_ctx,
                       Matrix *x_hat_history, Vector *t_history) {
    if (!obs || !st || dt <= 0.0 || !x_hat_history || !t_history) return -1;

    st->t = t0;
    int n_steps = (int)((tf - t0) / dt);
    if (n_steps <= 0) return -1;
    if (x_hat_history->rows < n_steps + 1 || x_hat_history->cols != obs->n) return -1;
    if (t_history->size < n_steps + 1) return -1;

    /* Record initial state */
    for (int j = 0; j < obs->n; j++)
        x_hat_history->data[j] = st->x_hat->data[j];
    t_history->data[0] = t0;

    Vector *u = vector_create(obs->m);
    Vector *y = vector_create(obs->p);
    if (!u || !y) { vector_free(u); vector_free(y); return -1; }
    if (!u_func) vector_zero(u);
    if (!y_func) vector_zero(y);

    for (int step = 1; step <= n_steps; step++) {
        double t = t0 + step * dt;

        /* Get input and measurement at current time */
        if (u_func) {
            Vector *u_t = u_func(t, u_ctx);
            if (u_t && u_t->size == obs->m) vector_copy(u_t, u);
        }
        if (y_func) {
            Vector *y_t = y_func(t, y_ctx);
            if (y_t && y_t->size == obs->p) vector_copy(y_t, y);
        }

        /* Step observer */
        observer_step_rk4(obs, st, u, y, dt);

        /* Record */
        for (int j = 0; j < obs->n; j++)
            x_hat_history->data[step * obs->n + j] = st->x_hat->data[j];
        t_history->data[step] = t;
    }

    vector_free(u); vector_free(y);
    return n_steps;
}

int observer_simulate_with_error(FullOrderObserver *obs, ObserverState *st,
                                  const Vector *x0_true,
                                  double t0, double tf, double dt,
                                  Vector *(*u_func)(double t, void *ctx), void *u_ctx,
                                  Matrix *x_true_history, Matrix *x_hat_history,
                                  Matrix *x_err_history, Vector *t_history) {
    if (!obs || !st || !x0_true || !x_true_history || !x_hat_history
        || !x_err_history || !t_history) return -1;

    int n = obs->n, p = obs->p;
    st->t = t0;
    int n_steps = (int)((tf - t0) / dt);
    if (n_steps <= 0) return -1;

    /* True state initialization and integration */
    Vector *x_true = vector_create_copy(x0_true);
    Vector *x_dot = vector_create(n);
    Vector *y_meas = vector_create(p);
    Vector *u = vector_create(obs->m);
    if (!x_true || !x_dot || !y_meas || !u) {
        vector_free(x_true); vector_free(x_dot);
        vector_free(y_meas); vector_free(u); return -1;
    }
    if (!u_func) vector_zero(u);

    /* Record initial */
    for (int j = 0; j < n; j++) {
        x_true_history->data[j] = x0_true->data[j];
        x_hat_history->data[j] = st->x_hat->data[j];
        x_err_history->data[j] = x0_true->data[j] - st->x_hat->data[j];
    }
    t_history->data[0] = t0;

    for (int step = 1; step <= n_steps; step++) {
        double t = t0 + step * dt;

        if (u_func) {
            Vector *u_t = u_func(t, u_ctx);
            if (u_t && u_t->size == obs->m) vector_copy(u_t, u);
        }

        /* True plant: x_dot = A*x + B*u */
        matrix_vector_multiply(obs->A, x_true, x_dot);
        Vector *Bu = vector_create(n);
        matrix_vector_multiply(obs->B, u, Bu);
        vector_add(x_dot, Bu, x_dot);
        vector_free(Bu);

        /* Euler step for true plant */
        for (int j = 0; j < n; j++) x_true->data[j] += dt * x_dot->data[j];

        /* Measurement */
        matrix_vector_multiply(obs->C, x_true, y_meas);

        /* Observer step */
        observer_step_rk4(obs, st, u, y_meas, dt);

        /* Record */
        for (int j = 0; j < n; j++) {
            x_true_history->data[step * n + j] = x_true->data[j];
            x_hat_history->data[step * n + j] = st->x_hat->data[j];
            x_err_history->data[step * n + j] = x_true->data[j] - st->x_hat->data[j];
        }
        t_history->data[step] = t;
    }

    vector_free(x_true); vector_free(x_dot);
    vector_free(y_meas); vector_free(u);
    return n_steps;
}

/* =========================================================================
 * L2/L3: Observer Properties
 * ========================================================================= */

int observer_verify_poles(const FullOrderObserver *obs,
                           const Complex *desired_poles, double tol) {
    if (!obs || !desired_poles) return -1;
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_copy) return -1;
    EigenResult *er = eigen_compute(A_obs_copy);
    if (!er) { matrix_free(A_obs_copy); return -1; }
    int n_match = eigen_verify_poles(desired_poles, obs->n, er, tol);
    eigen_result_free(er);
    matrix_free(A_obs_copy);
    return n_match;
}

int observer_transfer_function_y(const FullOrderObserver *obs,
                                  double **num, double *den) {
    if (!obs || !num || !den) return -1;
    /* Compute characteristic polynomial of A_obs for denominator */
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_copy) return -1;
    matrix_charpoly(A_obs_copy, den);
    /* Numerator coefficients require symbolic computation of adj(sI-A_obs)*L */
    /* Simplified: compute dc gain = -(A_obs)^{-1} * L */
    matrix_free(A_obs_copy);
    return 0;
}

int observer_dc_gain(const FullOrderObserver *obs, Matrix *dc_gain) {
    if (!obs || !dc_gain) return -1;
    int n = obs->n, p = obs->p;
    if (dc_gain->rows != n || dc_gain->cols != p) return -1;

    /* DC gain = -(A_obs)^{-1} * L */
    Matrix *A_obs_inv = matrix_create(n, n);
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_inv || !A_obs_copy) {
        matrix_free(A_obs_inv); matrix_free(A_obs_copy); return -1;
    }

    if (matrix_inverse(A_obs_copy, A_obs_inv) != 0) {
        matrix_free(A_obs_inv); matrix_free(A_obs_copy); return -1;
    }

    matrix_multiply(A_obs_inv, obs->L, dc_gain);
    matrix_scale(dc_gain, -1.0, dc_gain);

    matrix_free(A_obs_inv); matrix_free(A_obs_copy);
    return 0;
}

int observer_is_canonical(const FullOrderObserver *obs, double tol) {
    if (!obs) return 0;
    /* Check if A_obs is in observer companion form:
     * First column contains coefficients, rest is shifted identity.
     * This is a structural check on the matrix pattern. */
    int n = obs->n;
    const Matrix *Ao = obs->A_obs;
    for (int i = 0; i < n - 1; i++) {
        for (int j = 0; j < n; j++) {
            if (j == i + 1) {
                if (fabs(Ao->data[i * n + j] - 1.0) > tol) return 0;
            } else if (j != 0) {
                if (fabs(Ao->data[i * n + j]) > tol) return 0;
            }
        }
    }
    return 1;
}

void observer_print_eigenvalues(const FullOrderObserver *obs) {
    if (!obs) return;
    Matrix *A_obs_copy = matrix_create_copy(obs->A_obs);
    if (!A_obs_copy) return;
    EigenResult *er = eigen_compute(A_obs_copy);
    eigen_print(er, "Observer eigenvalues (A - L*C)");
    eigen_result_free(er);
    matrix_free(A_obs_copy);
}

void observer_print(const FullOrderObserver *obs) {
    if (!obs) return;
    printf("Full-Order Observer [n=%d, m=%d, p=%d]\n", obs->n, obs->m, obs->p);
    matrix_print(obs->A, "A");
    matrix_print(obs->B, "B");
    matrix_print(obs->C, "C");
    matrix_print(obs->L, "L (observer gain)");
    matrix_print(obs->A_obs, "A_obs = A - L*C");
    observer_print_eigenvalues(obs);
}
