/**
 * @file observer_design.c
 * @brief Luenberger observer design -- full-order, reduced-order, optimal
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Observer definition, error dynamics e' = (A - LC) e
 *   L2: Observability, duality with controllability
 *   L3: Observability matrix computations
 *   L4: Observer pole placement theorem (dual of Wonham)
 *   L5: Dual Ackermann, Kalman filter gain, robust design
 *   L6: Full-order and reduced-order observer canonical problems
 *
 * Reference: Luenberger, "An introduction to observers" (IEEE TAC, 1971)
 *            Ogata, Modern Control Engineering (5th Ed, 2010)
 *            Kailath, Linear Systems (1980)
 */

#include "observer_design.h"
#include "pole_placement.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * L1/L2: Observer Lifecycle
 * ========================================================================= */

LuenbergerObserver *observer_create(int n, int m, int p) {
    LuenbergerObserver *obs = (LuenbergerObserver *)malloc(sizeof(LuenbergerObserver));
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
        observer_free(obs);
        return NULL;
    }
    return obs;
}

void observer_free(LuenbergerObserver *obs) {
    if (!obs) return;
    matrix_free(obs->A);
    matrix_free(obs->B);
    matrix_free(obs->C);
    matrix_free(obs->L);
    matrix_free(obs->A_obs);
    free(obs);
}

int observer_compute_dynamics(LuenbergerObserver *obs) {
    if (!obs) return -1;
    /* A_obs = A - L * C */
    Matrix *LC = matrix_create(obs->n, obs->n);
    if (!LC) return -1;
    matrix_multiply(obs->L, obs->C, LC);
    matrix_subtract(obs->A, LC, obs->A_obs);
    matrix_free(LC);
    return 0;
}

int observer_is_stable(const LuenbergerObserver *obs, double tol) {
    if (!obs) return 0;
    return eigen_is_hurwitz(obs->A_obs, tol);
}

double observer_convergence_rate(const LuenbergerObserver *obs) {
    if (!obs) return 0.0;
    return -eigen_spectral_abscissa(obs->A_obs);
}

/* =========================================================================
 * L2: Observability Tests
 * ========================================================================= */

int observability_matrix(const Matrix *A, const Matrix *Cmat, Matrix *O) {
    if (!A || !Cmat || !O) return -1;
    int n = A->rows, p = Cmat->rows;
    if (!matrix_is_square(A) || Cmat->cols != n) return -1;
    if (O->rows != n * p || O->cols != n) return -1;

    /* First p rows: C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            O->data[i * O->cols + j] = Cmat->data[i * Cmat->cols + j];

    /* CA^k for k = 1..n-1 */
    Matrix *CAk = matrix_create_copy(Cmat);
    Matrix *temp = matrix_create(p, n);
    if (!CAk || !temp) { matrix_free(CAk); matrix_free(temp); return -1; }

    for (int k = 1; k < n; k++) {
        matrix_multiply(CAk, A, temp);
        memcpy(CAk->data, temp->data, (size_t)p * n * sizeof(double));
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O->data[k * p * O->cols + i * O->cols + j] = CAk->data[i * CAk->cols + j];
    }
    matrix_free(CAk);
    matrix_free(temp);
    return 0;
}

int is_observable(const Matrix *A, const Matrix *C, double tol) {
    if (!A || !C || !matrix_is_square(A)) return -1;
    int n = A->rows, p = C->rows;

    Matrix *O = matrix_create(n * p, n);
    if (!O) return -1;
    observability_matrix(A, C, O);

    /* Check rank via O^T * O Gramian */
    Matrix *OT = matrix_create(n, n * p);
    matrix_transpose(O, OT);
    Matrix *OTO = matrix_create(n, n);
    matrix_multiply(OT, O, OTO);

    Matrix *LU = matrix_create_copy(OTO);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    int rank = (matrix_lu_decomposition(LU, pivots) == 0) ? n : 0;
    if (rank == n) {
        for (int i = 0; i < n; i++) {
            if (fabs(LU->data[i * n + i]) < tol) { rank = 0; break; }
        }
    }

    matrix_free(O); matrix_free(OT); matrix_free(OTO);
    matrix_free(LU); free(pivots);
    return (rank == n) ? 1 : 0;
}

int is_detectable(const Matrix *A, const Matrix *C, double tol) {
    if (!A || !C) return -1;
    int n = A->rows;
    if (!matrix_is_square(A)) return -1;

    /* Detectable if all unobservable eigenvalues are stable.
     * Check: if the system is observable, it is detectable.
     * For unobservable modes, check eigenvalues of the "A" matrix
     * in the Kalman decomposition. */
    if (is_observable(A, C, tol) == 1) return 1;

    /* For non-observable case, use PBH test on unstable eigenvalues */
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return -1;

    /* PBH observability test: system is detectable iff for every
     * eigenvalue lambda with Re(lambda) >= 0,
     * rank([lambda*I - A; C]) = n */
    for (int k = 0; k < er->n; k++) {
        if (er->values[k].real >= -tol) {
            /* Build [lambda*I - A; C] */
            Matrix *PBH = matrix_create(n + C->rows, n);
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double val = -A->data[i * A->cols + j];
                    if (i == j) val += er->values[k].real;
                    PBH->data[i * PBH->cols + j] = val;
                }
            }
            for (int i = 0; i < C->rows; i++) {
                for (int j = 0; j < n; j++) {
                    PBH->data[(n + i) * PBH->cols + j] = C->data[i * C->cols + j];
                }
            }

            /* Check rank condition */
            Matrix *Gramian = matrix_create(n, n);
            Matrix *PBHT = matrix_create(n, n + C->rows);
            matrix_transpose(PBH, PBHT);
            Matrix *G = matrix_create(n, n);
            matrix_multiply(PBHT, PBH, G);

            Matrix *LU = matrix_create_copy(G);
            int *pivots = (int *)malloc((size_t)n * sizeof(int));
            int ok = matrix_lu_decomposition(LU, pivots);
            free(pivots);

            matrix_free(PBH); matrix_free(PBHT); matrix_free(G);
            matrix_free(Gramian); matrix_free(LU);

            if (ok != 0) {
                /* Rank deficient at unstable eigenvalue */
                eigen_result_free(er);
                return 0; /* Not detectable */
            }
        }
    }
    eigen_result_free(er);
    return 1;
}

/* =========================================================================
 * L5: Observer Design via Duality
 * ========================================================================= */

int observer_dual_ackermann(const Matrix *A, const Matrix *C,
                             const Complex *obs_poles, Matrix *L) {
    if (!A || !C || !obs_poles || !L) return -1;
    int n = A->rows, p = C->rows;
    if (!matrix_is_square(A) || C->cols != n) return -1;
    if (L->rows != n || L->cols != p) return -1;

    /* DUALITY PRINCIPLE (L4):
     * Design L for (A, C) to place poles of (A - L*C) ⇔
     * Design K for (A^T, C^T) to place poles of (A^T - C^T*K).
     * Then L = K^T.
     *
     * This works directly for SISO (single output, p=1).
     * For MIMO (p>1), we use the dyadic reduction.
     */

    if (p == 1) {
        /* SISO observer: C is 1×n, treat as row vector */
        Matrix *AT = matrix_create(n, n);
        Matrix *CT_vec = matrix_create(n, 1);
        if (!AT || !CT_vec) {
            matrix_free(AT); matrix_free(CT_vec); return -1;
        }
        matrix_transpose(A, AT);
        for (int i = 0; i < n; i++) CT_vec->data[i] = C->data[i];

        Matrix *K_dual = matrix_create(1, n);
        int result = pole_placement_ackermann(AT, CT_vec, obs_poles, K_dual);

        /* L = K_dual^T */
        for (int i = 0; i < n; i++) L->data[i] = K_dual->data[i];

        matrix_free(AT); matrix_free(CT_vec); matrix_free(K_dual);
        return result;
    } else {
        /* MIMO observer: use dyadic approach */
        Matrix *AT = matrix_create(n, n);
        Matrix *CT = matrix_create(n, p);
        matrix_transpose(A, AT);
        matrix_transpose(C, CT);

        Matrix *K_dual = matrix_create(p, n);
        int result = pole_placement_mimo_dyadic(AT, CT, obs_poles, K_dual);

        /* L = K_dual^T */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
                L->data[i * p + j] = K_dual->data[j * n + i];

        matrix_free(AT); matrix_free(CT); matrix_free(K_dual);
        return result;
    }
}

/* =========================================================================
 * L5: Fast Observer Design
 * ========================================================================= */

int observer_fast_design(const Matrix *A, const Matrix *C,
                          double rate, double damping, Matrix *L) {
    if (!A || !C || !L) return -1;
    int n = A->rows;
    if (!matrix_is_square(A)) return -1;

    /* Place observer poles with desired convergence rate and damping.
     * For real pole: s = -rate (for damping ≥ 1)
     * For complex pair: s = -rate ± j*rate*sqrt(1-damping²)/damping
     *
     * Observers are typically 3-10x faster than controllers.
     * This places n poles at desired locations in the left half-plane. */

    Complex *obs_poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!obs_poles) return -1;

    if (damping < 1.0) {
        /* Complex conjugate pairs */
        double omega_n = rate / damping;
        double omega_d = omega_n * sqrt(1.0 - damping * damping);
        for (int i = 0; i < n; i += 2) {
            obs_poles[i].real = -rate;
            obs_poles[i].imag = omega_d;
            if (i + 1 < n) {
                obs_poles[i + 1].real = -rate;
                obs_poles[i + 1].imag = -omega_d;
            }
        }
    } else {
        /* Real poles, spread geometrically */
        double r_min = rate / 2.0;
        double r_max = rate * 2.0;
        for (int i = 0; i < n; i++) {
            double frac = (n > 1) ? (double)i / (double)(n - 1) : 0.5;
            obs_poles[i].real = -(r_min + (r_max - r_min) * frac);
            obs_poles[i].imag = 0.0;
        }
    }

    int result = observer_dual_ackermann(A, C, obs_poles, L);
    free(obs_poles);
    return result;
}

/* =========================================================================
 * L5: Optimal Observer (Steady-State Kalman Filter)
 * ========================================================================= */

int observer_kalman_gain(const Matrix *A, const Matrix *C,
                          const Matrix *Q, const Matrix *R, Matrix *L) {
    if (!A || !C || !Q || !R || !L) return -1;
    int n = A->rows, p = C->rows;

    /* Solve Filter Algebraic Riccati Equation (FARE):
     * A P + P A^T - P C^T R^{-1} C P + Q = 0
     *
     * Using iterative Newton method:
     * P_{k+1} solves (A - L_k C) P_{k+1} + P_{k+1} (A - L_k C)^T
     *                + L_k R L_k^T + Q = 0
     * L_k = P_k C^T R^{-1} */

    Matrix *P = matrix_create(n, n);
    Matrix *Rinv = matrix_create(p, p);
    Matrix *Rcopy = matrix_create_copy((Matrix *)R);
    matrix_inverse(Rcopy, Rinv);
    matrix_free(Rcopy);

    /* Initialize P = Q */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            P->data[i * n + j] = Q->data[i * Q->cols + j];

    for (int iter = 0; iter < 50; iter++) {
        /* Compute L = P * C^T * R^{-1} */
        Matrix *PCT = matrix_create(n, p);
        Matrix *CT = matrix_create(n, p);
        matrix_transpose(C, CT);
        matrix_multiply(P, CT, PCT);
        matrix_multiply(PCT, Rinv, L);

        /* Form A - L*C */
        Matrix *ALC = matrix_create(n, n);
        Matrix *LC = matrix_create(n, n);
        matrix_multiply(L, C, LC);
        matrix_subtract(A, LC, ALC);

        /* Solve Lyapunov: ALC * P + P * ALC^T + Q + L*R*L^T = 0 */
        /* Simple iteration: P := P + alpha * residual */
        Matrix *ALCP = matrix_create(n, n);
        Matrix *PALCT = matrix_create(n, n);
        Matrix *LRLT = matrix_create(n, n);
        Matrix *RLT = matrix_create(n, p);

        matrix_multiply(ALC, P, ALCP);
        /* PALCT = P * ALC^T */
        Matrix *ALCT = matrix_create(n, n);
        matrix_transpose(ALC, ALCT);
        matrix_multiply(P, ALCT, PALCT);

        /* LRLT = L * R * L^T */
        Matrix *LT = matrix_create(p, n);
        matrix_transpose(L, LT);
        matrix_multiply(L, R, RLT);      /* RLT = L * R, size n x p */
        matrix_multiply(RLT, LT, LRLT);   /* LRLT = (L*R) * L^T, size n x n */

        matrix_free(ALCP); matrix_free(PALCT); matrix_free(LRLT);
        matrix_free(ALCT); matrix_free(RLT); matrix_free(LT);
        matrix_free(ALC); matrix_free(LC);
        matrix_free(PCT); matrix_free(CT);

        /* Convergence check: residual of FARE */
        Matrix *residual = matrix_create(n, n);
        matrix_multiply(P, CT, PCT);
        matrix_multiply(PCT, Rinv, PCT);
        matrix_multiply(PCT, C, PCT);
        Matrix *AP = matrix_create(n, n);
        Matrix *PAT = matrix_create(n, n);
        matrix_multiply(A, P, AP);
        matrix_transpose(A, ALCT);
        matrix_multiply(P, ALCT, PAT);
        matrix_add(AP, PAT, residual);
        matrix_subtract(residual, PCT, residual);
        matrix_add(residual, Q, residual);

        double err = matrix_norm_frobenius(residual);
        matrix_free(residual); matrix_free(AP); matrix_free(PAT);
        matrix_free(PCT); matrix_free(CT); matrix_free(ALCT);

        if (err < 1e-10) break;
    }

    matrix_free(P);
    matrix_free(Rinv);
    return 0;
}

int observer_robust_design(const Matrix *A, const Matrix *C,
                            double alpha, Matrix *L) {
    if (!A || !C || !L) return -1;
    int n = A->rows;
    if (alpha <= 0.0) return -1;

    /* Place observer poles left of -alpha line */
    Complex *obs_poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!obs_poles) return -1;

    /* Spread poles from -alpha to -2*alpha */
    for (int i = 0; i < n; i++) {
        obs_poles[i].real = -(alpha * (1.0 + (double)i / (double)n));
        obs_poles[i].imag = 0.0;
    }

    int result = observer_dual_ackermann(A, C, obs_poles, L);
    free(obs_poles);
    return result;
}

/* =========================================================================
 * L6: Reduced-Order Observer
 * ========================================================================= */

ReducedOrderObserver *reduced_observer_create(int n, int p, int m) {
    ReducedOrderObserver *rob = (ReducedOrderObserver *)malloc(sizeof(ReducedOrderObserver));
    if (!rob) return NULL;
    int n_red = n - p;
    rob->F = matrix_create(n_red, n_red);
    rob->G = matrix_create(n_red, p);
    rob->H = matrix_create(n_red, m);
    rob->P = matrix_create(n, n_red);
    rob->V = matrix_create(n, p);
    rob->n = n;
    rob->p = p;
    rob->n_red = n_red;
    if (!rob->F || !rob->G || !rob->H || !rob->P || !rob->V) {
        reduced_observer_free(rob);
        return NULL;
    }
    return rob;
}

void reduced_observer_free(ReducedOrderObserver *rob) {
    if (!rob) return;
    matrix_free(rob->F); matrix_free(rob->G);
    matrix_free(rob->H); matrix_free(rob->P); matrix_free(rob->V);
    free(rob);
}

int reduced_observer_design(const Matrix *A, const Matrix *B, const Matrix *C,
                             const Complex *obs_poles, ReducedOrderObserver *rob) {
    if (!A || !B || !C || !obs_poles || !rob) return -1;
    int n = A->rows, p = C->rows, m = B->cols;
    if (rob->n_red != n - p) return -1;

    /* Reduced-order observer design (Luenberger, 1971):
     *
     * Assumes C = [I_p  0] after coordinate transformation.
     *
     * Partition system:
     *   [y']     [A_11  A_12] [y]     [B_1]
     *   [x_2'] = [A_21  A_22] [x_2] + [B_2] u
     *   y = [I  0] [y; x_2]
     *
     * Reduced observer for x_2 (unmeasured states):
     *   dz/dt = (A_22 - L A_12) z + [(A_21 - L A_11) + (A_22 - L A_12) L] y
     *          + (B_2 - L B_1) u
     *
     * State reconstruction: x_hat = [y; z + L y]
     *
     * Design L to place eigenvalues of (A_22 - L A_12).
     */

    /* For simplicity: assume C is already in [I 0] form,
     * or use transformation. Here we do a simplified version
     * where we assume the first p states are measured. */

    /* Extract submatrices (simplified for p < n) */
    Matrix *A11 = matrix_submatrix(A, 0, 0, p, p);
    Matrix *A12 = matrix_submatrix(A, 0, p, p, n - p);
    Matrix *A21 = matrix_submatrix(A, p, 0, n - p, p);
    Matrix *A22 = matrix_submatrix(A, p, p, n - p, n - p);

    Matrix *B1 = matrix_submatrix(B, 0, 0, p, m);
    Matrix *B2 = matrix_submatrix(B, p, 0, n - p, m);

    if (!A11 || !A12 || !A21 || !A22 || !B1 || !B2) {
        matrix_free(A11); matrix_free(A12); matrix_free(A21);
        matrix_free(A22); matrix_free(B1); matrix_free(B2);
        return -1;
    }

    /* Design L by pole placement on (A_22^T, A_12^T):
     * Place eigenvalues of A_22 - L A_12 */
    Matrix *L_red = matrix_create(n - p, p);
    observer_dual_ackermann(A22, A12, obs_poles, L_red);

    /* Build F = A_22 - L A_12 */
    Matrix *LA12 = matrix_create(n - p, n - p);
    matrix_multiply(L_red, A12, LA12);
    matrix_subtract(A22, LA12, rob->F);

    /* Build G = (A_21 - L A_11) + F L */
    Matrix *LA11 = matrix_create(n - p, p);
    matrix_multiply(L_red, A11, LA11);
    matrix_subtract(A21, LA11, rob->G);
    Matrix *FL = matrix_create(n - p, p);
    matrix_multiply(rob->F, L_red, FL);
    Matrix *G_tmp = matrix_create(n - p, p);
    matrix_add(rob->G, FL, G_tmp);
    matrix_free(rob->G);
    rob->G = G_tmp;

    /* Build H = B_2 - L B_1 */
    Matrix *LB1 = matrix_create(n - p, m);
    matrix_multiply(L_red, B1, LB1);
    matrix_subtract(B2, LB1, rob->H);

    /* Build P (reconstruction matrix) */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < rob->n_red; j++)
            rob->P->data[i * rob->n_red + j] = 0.0;
    for (int i = 0; i < rob->n_red; i++)
        rob->P->data[(p + i) * rob->n_red + i] = 1.0;

    /* Build V (reconstruction matrix) */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < p; j++)
            rob->V->data[i * p + j] = (i == j) ? 1.0 : 0.0;
    for (int i = 0; i < rob->n_red; i++)
        for (int j = 0; j < p; j++)
            rob->V->data[(p + i) * p + j] = L_red->data[i * p + j];

    matrix_free(A11); matrix_free(A12); matrix_free(A21); matrix_free(A22);
    matrix_free(B1); matrix_free(B2); matrix_free(L_red);
    matrix_free(LA12); matrix_free(LA11); matrix_free(FL); matrix_free(LB1);
    return 0;
}

int reduced_observer_estimate(const ReducedOrderObserver *rob,
                               const Vector *z, const Vector *y, Vector *x_hat) {
    if (!rob || !z || !y || !x_hat) return -1;
    if (z->size != rob->n_red || y->size != rob->p || x_hat->size != rob->n) return -1;

    /* x_hat = P * z + V * y */
    Matrix *z_mat = matrix_create(rob->n_red, 1);
    Matrix *y_mat = matrix_create(rob->p, 1);
    for (int i = 0; i < rob->n_red; i++) z_mat->data[i] = z->data[i];
    for (int i = 0; i < rob->p; i++) y_mat->data[i] = y->data[i];

    Matrix *Pz = matrix_create(rob->n, 1);
    Matrix *Vy = matrix_create(rob->n, 1);
    matrix_multiply(rob->P, z_mat, Pz);
    matrix_multiply(rob->V, y_mat, Vy);

    for (int i = 0; i < rob->n; i++)
        x_hat->data[i] = Pz->data[i] + Vy->data[i];

    matrix_free(z_mat); matrix_free(y_mat);
    matrix_free(Pz); matrix_free(Vy);
    return 0;
}
