/**
 * @file reduced_observer.c
 * @brief Core reduced-order Luenberger observer implementation
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ReducedObserver create/free/reset/print lifecycle
 *   L2: Output injection, innovation form, state reconstruction
 *   L3: Observer dynamics in transformed coordinates
 *   L4: Separation principle verification, augmented system construction
 *   L5: Continuous-time (Euler, RK4) and discrete-time update
 *   L6: Canonical system observers (DC motor, pendulum, MSD)
 *   L7: Application observers (distillation, aircraft, boost converter)
 *
 * The reduced-order observer estimates only n-p states, achieving
 * computational savings of (n/(n-p))^2 per update compared to a full-order
 * observer, while maintaining exact asymptotic reconstruction for
 * observable systems.
 *
 * Observer dynamics (innovation form):
 *   dz/dt = F * z + G * u + H * y
 *   x2_hat = z + L * y
 *   x_hat = T_inv * [y; x2_hat]
 *
 * where F = A22 - L*A12, G = B2 - L*B1, H = A21 - L*A11 + F*L.
 *
 * Reference: Luenberger (1971), Friedland (1996), O'Reilly (1983)
 */

#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* =========================================================================
 * L1: Observer Lifecycle
 * ========================================================================= */

ReducedObserver* ro_observer_create(const ROSystem *sys,
                                    const ReducedObserverConfig *config) {
    if (!sys || !sys->A || !sys->B || !sys->C || !config) return NULL;
    int n = sys->n, m = sys->m, p = sys->p;
    if (n <= 0 || m <= 0 || p <= 0 || p >= n) return NULL;
    int np = n - p;

    /* Step 1: Find separation transformation */
    CoordinateTransform *ct = ro_find_separation_transform(sys->C, n, p);
    if (!ct) return NULL;

    /* Step 2: Apply similarity transform */
    RO_Matrix *A_bar = NULL, *B_bar = NULL, *C_bar = NULL;
    if (!ro_similarity_transform(sys->A, sys->B, sys->C, ct->T,
                                 &A_bar, &B_bar, &C_bar)) {
        ro_coordinate_transform_free(ct);
        return NULL;
    }

    /* Step 3: Extract state partition */
    StatePartition *sp = ro_extract_state_partition(A_bar, B_bar, n, p, m);
    ro_matrix_free(A_bar); ro_matrix_free(B_bar); ro_matrix_free(C_bar);
    if (!sp) { ro_coordinate_transform_free(ct); return NULL; }

    /* Step 4: Design observer gain */
    ObserverGainResult *gain_result = ro_design_observer_gain(sp, config);
    if (!gain_result || !gain_result->success) {
        ro_state_partition_free(sp);
        ro_coordinate_transform_free(ct);
        if (gain_result) ro_gain_result_free(gain_result);
        return NULL;
    }

    /* Step 5: Allocate observer structure */
    ReducedObserver *obs = (ReducedObserver*)calloc(1, sizeof(ReducedObserver));
    if (!obs) {
        ro_state_partition_free(sp);
        ro_coordinate_transform_free(ct);
        ro_gain_result_free(gain_result);
        return NULL;
    }

    obs->n = n;
    obs->p = p;
    obs->n_minus_p = np;
    obs->sys = sp;
    obs->L = gain_result->L; /* Take ownership */
    gain_result->L = NULL;
    ro_gain_result_free(gain_result);

    /* F = A22 - L * A12 */
    RO_Matrix *LA12 = ro_matrix_mult(obs->L, sp->A12);
    obs->F = ro_matrix_sub(sp->A22, LA12);
    ro_matrix_free(LA12);

    /* G = B2 - L * B1 */
    RO_Matrix *LB1 = ro_matrix_mult(obs->L, sp->B1);
    obs->G = ro_matrix_sub(sp->B2, LB1);
    ro_matrix_free(LB1);

    /* H = A21 - L*A11 + F*L */
    RO_Matrix *LA11 = ro_matrix_mult(obs->L, sp->A11);
    RO_Matrix *A21_m_LA11 = ro_matrix_sub(sp->A21, LA11);
    ro_matrix_free(LA11);
    RO_Matrix *FL = ro_matrix_mult(obs->F, obs->L);
    obs->H = ro_matrix_add(A21_m_LA11, FL);
    ro_matrix_free(A21_m_LA11);
    ro_matrix_free(FL);

    /* Store transformation matrices */
    obs->T = ro_matrix_create_copy(ct->T);
    obs->T_inv = ro_matrix_create_copy(ct->T_inv);

    /* Initialize observer state */
    obs->z = ro_vector_create(np);
    obs->x2_hat = ro_vector_create(np);
    obs->y = ro_vector_create(p);

    obs->dt = config->dt;
    obs->is_discrete = config->discrete;
    obs->is_initialized = (obs->z && obs->x2_hat && obs->F && obs->G && obs->H);

    ro_coordinate_transform_free(ct);

    if (!obs->is_initialized) {
        ro_observer_free(obs);
        return NULL;
    }
    return obs;
}

void ro_observer_free(ReducedObserver *obs) {
    if (!obs) return;
    ro_state_partition_free(obs->sys);
    ro_vector_free(obs->z);
    ro_vector_free(obs->x_hat);
    ro_vector_free(obs->x2_hat);
    ro_vector_free(obs->y);
    ro_matrix_free(obs->L);
    ro_matrix_free(obs->F);
    ro_matrix_free(obs->G);
    ro_matrix_free(obs->H);
    ro_matrix_free(obs->T);
    ro_matrix_free(obs->T_inv);
    free(obs);
}

void ro_observer_reset(ReducedObserver *obs, const RO_Vector *x2_hat_0) {
    if (!obs || !x2_hat_0 || x2_hat_0->size != obs->n_minus_p) return;
    /* z = x2_hat - L*y */
    RO_Vector *Ly = ro_matrix_vec_mult(obs->L, obs->y);
    RO_Vector *z_new = ro_vector_sub(x2_hat_0, Ly);
    if (z_new) {
        ro_vector_free(obs->z);
        obs->z = z_new;
        /* x2_hat = z + L*y */
        ro_vector_free(obs->x2_hat);
        obs->x2_hat = ro_vector_add(z_new, Ly);
    }
    ro_vector_free(Ly);
}

void ro_observer_print(const ReducedObserver *obs) {
    if (!obs) { printf("ReducedObserver = NULL\n"); return; }
    printf("Reduced-Order Observer:\n");
    printf("  Full order n = %d, outputs p = %d, reduced order = %d\n",
           obs->n, obs->p, obs->n_minus_p);
    printf("  Mode: %s\n", obs->is_discrete ? "Discrete-Time" : "Continuous-Time");
    printf("  Initialized: %s\n", obs->is_initialized ? "YES" : "NO");
    ro_matrix_print(obs->L, "  Gain L");
    ro_matrix_print(obs->F, "  Dynamics F = A22 - L*A12");
    ro_vector_print(obs->z, "  Internal state z");
}

/* =========================================================================
 * L5: Continuous-Time Observer Update
 * ========================================================================= */

/**
 * @brief Compute observer derivative dz/dt = F*z + G*u + H*y
 */
static RO_Vector* observer_derivative(const ReducedObserver *obs,
                                      const RO_Vector *u) {
    /* F*z */
    RO_Vector *Fz = ro_matrix_vec_mult(obs->F, obs->z);
    /* G*u */
    RO_Vector *Gu = ro_matrix_vec_mult(obs->G, u);
    /* H*y */
    RO_Vector *Hy = ro_matrix_vec_mult(obs->H, obs->y);

    RO_Vector *Fz_Gu = ro_vector_add(Fz, Gu);
    RO_Vector *dz = ro_vector_add(Fz_Gu, Hy);

    ro_vector_free(Fz); ro_vector_free(Gu); ro_vector_free(Hy);
    ro_vector_free(Fz_Gu);
    return dz;
}

bool ro_observer_update_continuous(ReducedObserver *obs,
                                   const RO_Vector *u,
                                   const RO_Vector *y,
                                   double dt,
                                   RO_Vector **x_hat) {
    if (!obs || !u || !y || !x_hat || dt <= 0) return false;
    if (u->size != obs->sys->m || y->size != obs->p) return false;

    /* Store current output */
    for (int i = 0; i < obs->p; i++) obs->y->data[i] = y->data[i];

    /* Euler integration: z += dt * (F*z + G*u + H*y) */
    RO_Vector *dz = observer_derivative(obs, u);
    if (!dz) return false;

    for (int i = 0; i < obs->n_minus_p; i++) {
        obs->z->data[i] += dt * dz->data[i];
    }
    ro_vector_free(dz);

    /* Reconstruct x2_hat = z + L*y */
    ro_vector_free(obs->x2_hat);
    RO_Vector *Ly = ro_matrix_vec_mult(obs->L, obs->y);
    obs->x2_hat = ro_vector_add(obs->z, Ly);
    ro_vector_free(Ly);

    /* Reconstruct full state */
    return ro_reconstruct_full_state(obs->T_inv, obs->y, obs->x2_hat, x_hat);
}

bool ro_observer_update_rk4(ReducedObserver *obs,
                            const RO_Vector *u,
                            const RO_Vector *y,
                            double dt,
                            RO_Vector **x_hat) {
    if (!obs || !u || !y || !x_hat || dt <= 0) return false;
    if (u->size != obs->sys->m || y->size != obs->p) return false;

    /* Store current y */
    for (int i = 0; i < obs->p; i++) obs->y->data[i] = y->data[i];

    int np = obs->n_minus_p;
    RO_Vector *z0 = ro_vector_create_copy(obs->z);
    if (!z0) return false;

    /* k1 = f(z, u, y) */
    RO_Vector *k1 = observer_derivative(obs, u);
    if (!k1) { ro_vector_free(z0); return false; }

    /* k2 = f(z + dt/2*k1, u, y) */
    for (int i = 0; i < np; i++) obs->z->data[i] = z0->data[i] + 0.5*dt * k1->data[i];
    RO_Vector *k2 = observer_derivative(obs, u);
    if (!k2) { ro_vector_free(z0); ro_vector_free(k1); return false; }

    /* k3 = f(z + dt/2*k2, u, y) */
    for (int i = 0; i < np; i++) obs->z->data[i] = z0->data[i] + 0.5*dt * k2->data[i];
    RO_Vector *k3 = observer_derivative(obs, u);
    if (!k3) { ro_vector_free(z0); ro_vector_free(k1); ro_vector_free(k2); return false; }

    /* k4 = f(z + dt*k3, u, y) */
    for (int i = 0; i < np; i++) obs->z->data[i] = z0->data[i] + dt * k3->data[i];
    RO_Vector *k4 = observer_derivative(obs, u);
    if (!k4) {
        ro_vector_free(z0); ro_vector_free(k1); ro_vector_free(k2);
        ro_vector_free(k3); return false;
    }

    /* z_next = z + dt/6*(k1 + 2*k2 + 2*k3 + k4) */
    for (int i = 0; i < np; i++) {
        obs->z->data[i] = z0->data[i] + (dt/6.0) * (
            k1->data[i] + 2.0*k2->data[i] + 2.0*k3->data[i] + k4->data[i]);
    }

    ro_vector_free(z0); ro_vector_free(k1); ro_vector_free(k2);
    ro_vector_free(k3); ro_vector_free(k4);

    /* Reconstruct */
    ro_vector_free(obs->x2_hat);
    RO_Vector *Ly = ro_matrix_vec_mult(obs->L, obs->y);
    obs->x2_hat = ro_vector_add(obs->z, Ly);
    ro_vector_free(Ly);

    return ro_reconstruct_full_state(obs->T_inv, obs->y, obs->x2_hat, x_hat);
}

/* =========================================================================
 * L5: Discrete-Time Observer Update
 * ========================================================================= */

bool ro_observer_update_discrete(ReducedObserver *obs,
                                 const RO_Vector *u,
                                 const RO_Vector *y_next,
                                 RO_Vector **x_hat) {
    if (!obs || !u || !y_next || !x_hat) return false;

    /* z[k+1] = F*z[k] + G*u[k] + H*y[k] */
    RO_Vector *Fz = ro_matrix_vec_mult(obs->F, obs->z);
    RO_Vector *Gu = ro_matrix_vec_mult(obs->G, u);
    RO_Vector *Hy = ro_matrix_vec_mult(obs->H, obs->y);

    RO_Vector *Fz_Gu = ro_vector_add(Fz, Gu);
    RO_Vector *z_next = ro_vector_add(Fz_Gu, Hy);
    ro_vector_free(Fz); ro_vector_free(Gu); ro_vector_free(Hy);
    ro_vector_free(Fz_Gu);

    /* Update internal state */
    ro_vector_free(obs->z);
    obs->z = z_next;

    /* Update y */
    for (int i = 0; i < obs->p; i++) obs->y->data[i] = y_next->data[i];

    /* Reconstruct */
    ro_vector_free(obs->x2_hat);
    RO_Vector *Ly = ro_matrix_vec_mult(obs->L, obs->y);
    obs->x2_hat = ro_vector_add(obs->z, Ly);
    ro_vector_free(Ly);

    return ro_reconstruct_full_state(obs->T_inv, obs->y, obs->x2_hat, x_hat);
}

bool ro_observer_update_predict_correct(ReducedObserver *obs,
                                        const RO_Vector *u,
                                        const RO_Vector *y_current,
                                        const RO_Vector *y_next,
                                        RO_Vector **x_hat) {
    if (!obs || !u || !y_current || !y_next || !x_hat) return false;

    /* Store current output */
    for (int i = 0; i < obs->p; i++) obs->y->data[i] = y_current->data[i];

    /* Prediction: x2_pred = F_d*x2_hat + (A21 + F*L)*y + B2*u */
    RO_Vector *Fx2 = ro_matrix_vec_mult(obs->F, obs->x2_hat);
    /* H includes A21 - L*A11 + F*L, so H*y is essentially the y-contribution */
    RO_Vector *Hy = ro_matrix_vec_mult(obs->H, obs->y);
    RO_Vector *Gu = ro_matrix_vec_mult(obs->G, u);

    RO_Vector *Fx2_Hy = ro_vector_add(Fx2, Hy);
    RO_Vector *x2_pred = ro_vector_add(Fx2_Hy, Gu);
    ro_vector_free(Fx2); ro_vector_free(Hy); ro_vector_free(Gu);
    ro_vector_free(Fx2_Hy);

    /* Update y to next */
    for (int i = 0; i < obs->p; i++) obs->y->data[i] = y_next->data[i];

    /* Correction: x2_hat = x2_pred + L*(y_next - A11*y_current - A12*x2_pred - B1*u) */
    RO_Vector *A11y = ro_matrix_vec_mult(obs->sys->A11, y_current);
    RO_Vector *A12x2 = ro_matrix_vec_mult(obs->sys->A12, x2_pred);
    RO_Vector *B1u = ro_matrix_vec_mult(obs->sys->B1, u);

    /* predicted_y = A11*y + A12*x2_pred + B1*u */
    RO_Vector *A11y_A12x2 = ro_vector_add(A11y, A12x2);
    RO_Vector *y_pred = ro_vector_add(A11y_A12x2, B1u);
    ro_vector_free(A11y); ro_vector_free(A12x2); ro_vector_free(B1u);
    ro_vector_free(A11y_A12x2);

    /* innovation = y_next - y_pred */
    RO_Vector *innov = ro_vector_sub(obs->y, y_pred);
    ro_vector_free(y_pred);

    /* correction = L * innovation */
    RO_Vector *L_innov = ro_matrix_vec_mult(obs->L, innov);
    ro_vector_free(innov);

    /* x2_hat = x2_pred + L*innovation */
    ro_vector_free(obs->x2_hat);
    obs->x2_hat = ro_vector_add(x2_pred, L_innov);
    ro_vector_free(x2_pred); ro_vector_free(L_innov);

    /* Update z = x2_hat - L*y */
    RO_Vector *Ly_new = ro_matrix_vec_mult(obs->L, obs->y);
    ro_vector_free(obs->z);
    obs->z = ro_vector_sub(obs->x2_hat, Ly_new);
    ro_vector_free(Ly_new);

    return ro_reconstruct_full_state(obs->T_inv, obs->y, obs->x2_hat, x_hat);
}

/* =========================================================================
 * L2: State Reconstruction
 * ========================================================================= */

bool ro_observer_get_state(const ReducedObserver *obs, RO_Vector **x_hat) {
    if (!obs || !x_hat) return false;
    return ro_reconstruct_full_state(obs->T_inv, obs->y, obs->x2_hat, x_hat);
}

bool ro_observer_get_x2_hat(const ReducedObserver *obs, RO_Vector **x2_hat) {
    if (!obs || !x2_hat) return false;
    *x2_hat = ro_vector_create_copy(obs->x2_hat);
    return *x2_hat != NULL;
}

bool ro_observer_get_z(const ReducedObserver *obs, RO_Vector **z) {
    if (!obs || !z) return false;
    *z = ro_vector_create_copy(obs->z);
    return *z != NULL;
}

RO_Vector* ro_observer_compute_error(const ReducedObserver *obs,
                                     const RO_Vector *x_true) {
    if (!obs || !x_true || x_true->size != obs->n) return NULL;
    RO_Vector *x_hat_full = NULL;
    if (!ro_observer_get_state(obs, &x_hat_full)) return NULL;
    RO_Vector *error = ro_vector_sub(x_true, x_hat_full);
    ro_vector_free(x_hat_full);
    return error;
}

/* =========================================================================
 * L4: Separation Principle
 * ========================================================================= */

bool ro_verify_separation_principle(const RO_Matrix *A, const RO_Matrix *B,
                                    const RO_Matrix *K, const RO_Matrix *A_err,
                                    double tol) {
    if (!A || !B || !K || !A_err) return false;
    int n = A->rows;
    int np = A_err->rows;

    /* Controller eigenvalues: A_cl = A - B*K */
    RO_Matrix *BK = ro_matrix_mult(B, K);
    RO_Matrix *A_cl = ro_matrix_sub(A, BK);
    ro_matrix_free(BK);

    if (!A_cl) return false;

    /* Combined eigenvalues should be eig(A_cl) ∪ eig(A_err) */
    double *real_cl = (double*)malloc((size_t)n * sizeof(double));
    double *imag_cl = (double*)malloc((size_t)n * sizeof(double));
    double *real_obs = (double*)malloc((size_t)np * sizeof(double));
    double *imag_obs = (double*)malloc((size_t)np * sizeof(double));

    bool ok = (ro_matrix_eigenvalues(A_cl, real_cl, imag_cl) == 0 &&
               ro_matrix_eigenvalues(A_err, real_obs, imag_obs) == 0);
    ro_matrix_free(A_cl);

    if (!ok) {
        free(real_cl); free(imag_cl); free(real_obs); free(imag_obs);
        return false;
    }

    /* Build augmented system */
    RO_Matrix *A_aug = NULL;
    if (!ro_build_augmented_system(A, B, K, A_err, &A_aug)) {
        free(real_cl); free(imag_cl); free(real_obs); free(imag_obs);
        return false;
    }

    double *real_aug = (double*)malloc((size_t)(n+np) * sizeof(double));
    double *imag_aug = (double*)malloc((size_t)(n+np) * sizeof(double));
    ok = (ro_matrix_eigenvalues(A_aug, real_aug, imag_aug) == 0);
    ro_matrix_free(A_aug);

    if (!ok) {
        free(real_cl); free(imag_cl); free(real_obs); free(imag_obs);
        free(real_aug); free(imag_aug);
        return false;
    }

    /* Check union property */
    bool all_matched = true;
    bool *used = (bool*)calloc((size_t)(n + np), sizeof(bool));
    if (!used) { free(real_aug); free(imag_aug); free(real_cl); free(imag_cl); free(real_obs); free(imag_obs); return false; }

    for (int i = 0; i < n; i++) {
        bool found = false;
        for (int j = 0; j < n + np; j++) {
            if (used[j]) continue;
            double dx = real_cl[i] - real_aug[j];
            double dy = imag_cl[i] - imag_aug[j];
            if (sqrt(dx*dx + dy*dy) < tol) { used[j] = true; found = true; break; }
        }
        if (!found) all_matched = false;
    }
    for (int i = 0; i < np; i++) {
        bool found = false;
        for (int j = 0; j < n + np; j++) {
            if (used[j]) continue;
            double dx = real_obs[i] - real_aug[j];
            double dy = imag_obs[i] - imag_aug[j];
            if (sqrt(dx*dx + dy*dy) < tol) { used[j] = true; found = true; break; }
        }
        if (!found) all_matched = false;
    }

    free(real_cl); free(imag_cl); free(real_obs); free(imag_obs);
    free(real_aug); free(imag_aug); free(used);
    return all_matched;
}

bool ro_build_augmented_system(const RO_Matrix *A, const RO_Matrix *B,
                               const RO_Matrix *K, const RO_Matrix *A_err,
                               RO_Matrix **A_aug) {
    if (!A || !B || !K || !A_err || !A_aug) return false;
    int n = A->rows;
    int np = A_err->rows;
    int total = n + np;

    /* A_aug = [A-BK     BK    ]
     *         [ 0     A22-L*A12]
     * Dimensions: total × total
     */
    *A_aug = ro_matrix_create_zero(total, total);
    if (!*A_aug) return false;

    /* Top-left: A - B*K */
    RO_Matrix *BK = ro_matrix_mult(B, K);
    RO_Matrix *A_cl = ro_matrix_sub(A, BK);
    ro_matrix_free(BK);
    if (!A_cl) { ro_matrix_free(*A_aug); *A_aug = NULL; return false; }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            (*A_aug)->data[i * total + j] = A_cl->data[i * n + j];
        }
    }
    ro_matrix_free(A_cl);

    /* Top-right: B*K */
    RO_Matrix *BK2 = ro_matrix_mult(B, K);
    if (BK2) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < np; j++) {
                (*A_aug)->data[i * total + (n + j)] = BK2->data[i * np + j];
            }
        }
        ro_matrix_free(BK2);
    }

    /* Bottom-right: A_err */
    for (int i = 0; i < np; i++) {
        for (int j = 0; j < np; j++) {
            (*A_aug)->data[(n + i) * total + (n + j)] = A_err->data[i * np + j];
        }
    }

    return true;
}

/* =========================================================================
 * L6: Canonical System Observers
 * ========================================================================= */

ReducedObserver* ro_observer_dc_motor_create(double R, double L_val,
                                             double Kt, double J,
                                             double b,
                                             const ReducedObserverConfig *config) {
    /* DC motor model (2nd order):
     * State: x = [ω; i_a]
     *   dω/dt = -(b/J)*ω + (Kt/J)*i_a
     *   di_a/dt = -(Kt/L)*ω - (R/L)*i_a + (1/L)*Va
     *   y = ω (measured)
     *
     * A = [ -b/J     Kt/J    ]
     *     [ -Kt/L   -R/L     ]
     * B = [ 0; 1/L ]
     * C = [1  0]
     */
    ROSystem sys;
    sys.n = 2; sys.m = 1; sys.p = 1;
    sys.A = ro_matrix_create(2, 2);
    sys.B = ro_matrix_create(2, 1);
    sys.C = ro_matrix_create(1, 2);
    sys.D = ro_matrix_create_zero(1, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    /* A matrix */
    sys.A->data[0] = -b / J;      sys.A->data[1] = Kt / J;
    sys.A->data[2] = -Kt / L_val;  sys.A->data[3] = -R / L_val;

    /* B matrix */
    sys.B->data[0] = 0.0;
    sys.B->data[1] = 1.0 / L_val;

    /* C matrix */
    sys.C->data[0] = 1.0;
    sys.C->data[1] = 0.0;

    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

ReducedObserver* ro_observer_inverted_pendulum_create(double M, double m,
                                                       double l, double g,
                                                       const ReducedObserverConfig *config) {
    /* Inverted pendulum on cart (4th order linearized):
     * State: x = [x_cart; θ; dx_cart/dt; dθ/dt]
     * 2 outputs: cart position and pendulum angle
     * Reduced-order observer estimates velocities (order 2)
     */
    double Mt = M + m;

    ROSystem sys;
    sys.n = 4; sys.m = 1; sys.p = 2;
    sys.A = ro_matrix_create(4, 4);
    sys.B = ro_matrix_create(4, 1);
    sys.C = ro_matrix_create(2, 4);
    sys.D = ro_matrix_create_zero(2, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    /* Linearized A matrix (standard form) */
    double *a = sys.A->data;
    a[0] = 0; a[1] = 0; a[2] = 1; a[3] = 0;
    a[4] = 0; a[5] = 0; a[6] = 0; a[7] = 1;
    a[8] = 0; a[9] = -m*g/Mt; a[10] = 0; a[11] = 0;
    a[12] = 0; a[13] = Mt*g/(Mt*l); a[14] = 0; a[15] = 0;

    sys.B->data[2] = 1.0/Mt;
    sys.B->data[3] = -1.0/(Mt*l);

    sys.C->data[0] = 1; sys.C->data[1] = 0; sys.C->data[2] = 0; sys.C->data[3] = 0;
    sys.C->data[4] = 0; sys.C->data[5] = 1; sys.C->data[6] = 0; sys.C->data[7] = 0;

    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

ReducedObserver* ro_observer_msd_create(double m_val, double c, double k,
                                         const ReducedObserverConfig *config) {
    /* Mass-Spring-Damper (2nd order):
     * State: x = [position; velocity]
     *   d²x/dt² + (c/m)*dx/dt + (k/m)*x = (1/m)*F
     *   y = position (measured)
     *
     * A = [0      1    ]
     *     [-k/m  -c/m  ]
     * B = [0; 1/m]
     * C = [1  0]
     */
    ROSystem sys;
    sys.n = 2; sys.m = 1; sys.p = 1;
    sys.A = ro_matrix_create(2, 2);
    sys.B = ro_matrix_create(2, 1);
    sys.C = ro_matrix_create(1, 2);
    sys.D = ro_matrix_create_zero(1, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    sys.A->data[0] = 0.0;      sys.A->data[1] = 1.0;
    sys.A->data[2] = -k/m_val;  sys.A->data[3] = -c/m_val;

    sys.B->data[0] = 0.0;
    sys.B->data[1] = 1.0 / m_val;

    sys.C->data[0] = 1.0; sys.C->data[1] = 0.0;

    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

/* =========================================================================
 * L7: Application Observers
 * ========================================================================= */

ReducedObserver* ro_observer_distillation_create(double alpha, double F,
                                                  double zf, double V,
                                                  const ReducedObserverConfig *config) {
    /* Simplified binary distillation:
     * 2 states: [x_D (distillate composition); x_B (bottoms composition)]
     * 1 output: x_D (measured distillate composition)
     * Estimates x_B (bottoms composition)
     *
     * A = [ -V/H     V/H   ]
     *     [  V/H  -(V+F)/H ]
     * where H is holdup (assume H = 1 for simplicity)
     */
    double a11 = -V;
    double a12 = V;
    double a21 = V;
    double a22 = -(V + F);

    ROSystem sys;
    sys.n = 2; sys.m = 1; sys.p = 1;
    sys.A = ro_matrix_create(2, 2);
    sys.B = ro_matrix_create(2, 1);
    sys.C = ro_matrix_create(1, 2);
    sys.D = ro_matrix_create_zero(1, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    sys.A->data[0] = a11; sys.A->data[1] = a12;
    sys.A->data[2] = a21; sys.A->data[3] = a22;

    sys.B->data[0] = F * zf;
    sys.B->data[1] = 0.0;

    sys.C->data[0] = 1.0; sys.C->data[1] = 0.0;

    (void)alpha;
    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

ReducedObserver* ro_observer_aircraft_pitch_create(double Z_alpha, double Z_q,
                                                    double M_alpha, double M_q,
                                                    double M_delta,
                                                    const ReducedObserverConfig *config) {
    /* Aircraft short-period pitch dynamics:
     * State: x = [α (angle of attack); q (pitch rate)]
     *   dα/dt = Z_α*α + Z_q*q + Z_δ*δ_e    (Z_δ ≈ 0 typically)
     *   dq/dt = M_α*α + M_q*q + M_δ*δ_e
     *   y = q (pitch rate measured by gyro)
     *
     * A = [ Z_α   Z_q ]
     *     [ M_α   M_q ]
     * B = [ 0; M_δ ]
     * C = [0  1]
     */
    ROSystem sys;
    sys.n = 2; sys.m = 1; sys.p = 1;
    sys.A = ro_matrix_create(2, 2);
    sys.B = ro_matrix_create(2, 1);
    sys.C = ro_matrix_create(1, 2);
    sys.D = ro_matrix_create_zero(1, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    sys.A->data[0] = Z_alpha; sys.A->data[1] = Z_q;
    sys.A->data[2] = M_alpha; sys.A->data[3] = M_q;

    sys.B->data[0] = 0.0;
    sys.B->data[1] = M_delta;

    sys.C->data[0] = 0.0; sys.C->data[1] = 1.0;

    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

ReducedObserver* ro_observer_boost_converter_create(double L_val, double C_val,
                                                     double R_load, double Vin,
                                                     const ReducedObserverConfig *config) {
    /* DC-DC Boost Converter (averaged model, 2nd order):
     * State: x = [i_L (inductor current); v_C (capacitor voltage)]
     *   di_L/dt = -(1-D)*v_C/L + Vin/L
     *   dv_C/dt = (1-D)*i_L/C - v_C/(R*C)
     *   y = v_C (output voltage measured)
     *
     * Linearized around D=0.5:
     * A = [0        -(1-D)/L  ]
     *     [(1-D)/C   -1/(RC)  ]
     */
    double D = 0.5;
    ROSystem sys;
    sys.n = 2; sys.m = 1; sys.p = 1;
    sys.A = ro_matrix_create(2, 2);
    sys.B = ro_matrix_create(2, 1);
    sys.C = ro_matrix_create(1, 2);
    sys.D = ro_matrix_create_zero(1, 1);

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ro_matrix_free(sys.A); ro_matrix_free(sys.B);
        ro_matrix_free(sys.C); ro_matrix_free(sys.D);
        return NULL;
    }

    sys.A->data[0] = 0.0;                  sys.A->data[1] = -(1-D)/L_val;
    sys.A->data[2] = (1-D)/C_val;           sys.A->data[3] = -1.0/(R_load*C_val);

    sys.B->data[0] = 1.0/L_val;
    sys.B->data[1] = 0.0;

    sys.C->data[0] = 0.0; sys.C->data[1] = 1.0;

    (void)Vin;
    ReducedObserver *obs = ro_observer_create(&sys, config);
    ro_matrix_free(sys.A); ro_matrix_free(sys.B);
    ro_matrix_free(sys.C); ro_matrix_free(sys.D);
    return obs;
}

/* =========================================================================
 * L5: Innovation Analysis
 * ========================================================================= */

RO_Vector* ro_observer_innovation(const ReducedObserver *obs,
                                  const RO_Vector *y_measured) {
    if (!obs || !y_measured || y_measured->size != obs->p) return NULL;
    /* innovation = y_measured - y (stored in observer state from last update) */
    RO_Vector *innov = ro_vector_sub(y_measured, obs->y);
    return innov;
}

double ro_innovation_whiteness_test(const RO_Vector **innovations,
                                    int num_samples, int lag) {
    if (!innovations || num_samples < lag + 2 || lag < 0) return 0.0;
    /* Compute autocorrelation at given lag */
    double mean = 0.0;
    int dim = innovations[0]->size;

    for (int k = 0; k < num_samples; k++) {
        for (int i = 0; i < dim; i++) {
            mean += innovations[k]->data[i];
        }
    }
    mean /= (num_samples * dim);

    double corr = 0.0;
    int count = 0;
    for (int k = 0; k < num_samples - lag; k++) {
        for (int i = 0; i < dim; i++) {
            double a = innovations[k]->data[i] - mean;
            double b = innovations[k + lag]->data[i] - mean;
            corr += a * b;
            count++;
        }
    }
    if (count == 0) return 0.0;
    return corr / count;
}

double ro_observer_bandwidth(const ReducedObserver *obs) {
    if (!obs || !obs->F) return 0.0;
    int np = obs->n_minus_p;
    double *real = (double*)malloc((size_t)np * sizeof(double));
    double *imag = (double*)malloc((size_t)np * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return 0.0; }
    if (ro_matrix_eigenvalues(obs->F, real, imag) != 0) { free(real); free(imag); return 0.0; }

    /* Bandwidth ≈ magnitude of dominant pole */
    double max_mag = 0.0;
    for (int i = 0; i < np; i++) {
        double mag = sqrt(real[i]*real[i] + imag[i]*imag[i]);
        if (mag > max_mag) max_mag = mag;
    }
    free(real); free(imag);
    return max_mag;
}

double ro_observer_complexity_ratio(int n, int p) {
    if (n <= p || n <= 0 || p < 0) return 1.0;
    /* Ratio of operations: full-order O(n²) vs reduced-order O((n-p)²)
       Actually full-order is O(n²) per update, reduced is O((n-p)²).
       Ratio = n² / (n-p)² */
    double np = (double)(n - p);
    return (np > 0) ? (double)(n * n) / (np * np) : INFINITY;
}
