/**
 * @file duality_core.c
 * @brief Core Duality Theory Implementation
 *
 * Implements the fundamental duality map Φ(A,B,C,D) = (A^T, C^T, B^T, D^T),
 * the involution property verification, system allocation and validation,
 * and the inner product / adjoint operator framework.
 *
 * Knowledge points:
 *   L1: ss_system_t, duality_pair_t, duality_map_t allocation/validation
 *   L2: Duality map Φ application and involution verification
 *   L3: Adjoint operator ≡ matrix transpose (Hilbert space duality)
 *   L4: Duality Theorem: Φ(Φ(Σ)) = Σ (involution property)
 *   L5: Spectral verification of dual systems
 */

#include "duality_core.h"
#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ====================================================================
   L1: ss_system_t Memory Management
   ==================================================================== */

ss_system_t ss_system_alloc(int n, int m, int p)
{
    ss_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (n <= 0 || m <= 0 || p <= 0) return sys;

    sys.A = (double*)calloc((size_t)n * n, sizeof(double));
    sys.B = (double*)calloc((size_t)n * m, sizeof(double));
    sys.C = (double*)calloc((size_t)p * n, sizeof(double));
    sys.D = (double*)calloc((size_t)p * m, sizeof(double));
    sys.n = n;
    sys.m = m;
    sys.p = p;
    sys.is_discrete = false;
    sys.Ts = 0.0;

    if (!sys.A || !sys.B || !sys.C || !sys.D) {
        ss_system_free(&sys);
    }
    return sys;
}

void ss_system_free(ss_system_t *sys)
{
    if (!sys) return;
    free(sys->A); sys->A = NULL;
    free(sys->B); sys->B = NULL;
    free(sys->C); sys->C = NULL;
    free(sys->D); sys->D = NULL;
    sys->n = 0;
    sys->m = 0;
    sys->p = 0;
}

void ss_system_copy(const ss_system_t *src, ss_system_t *dst)
{
    if (!src || !dst) return;
    if (src->A && dst->A) mat_copy(src->n, src->n, src->A, dst->A);
    if (src->B && dst->B) mat_copy(src->n, src->m, src->B, dst->B);
    if (src->C && dst->C) mat_copy(src->p, src->n, src->C, dst->C);
    if (src->D && dst->D) mat_copy(src->p, src->m, src->D, dst->D);
    dst->n = src->n;
    dst->m = src->m;
    dst->p = src->p;
    dst->is_discrete = src->is_discrete;
    dst->Ts = src->Ts;
}

int ss_system_is_valid(const ss_system_t *sys)
{
    if (!sys) return 0;
    if (sys->n <= 0 || sys->m <= 0 || sys->p <= 0) return 0;
    if (!sys->A || !sys->B || !sys->C || !sys->D) return 0;
    return 1;
}

/* ====================================================================
   L1: duality_pair_t — Building Dual Systems
   ==================================================================== */

duality_pair_t duality_pair_alloc(int n, int m, int p)
{
    duality_pair_t dp;
    memset(&dp, 0, sizeof(dp));
    dp.primal = ss_system_alloc(n, m, p);
    dp.dual   = ss_system_alloc(n, p, m);  /* Note: m↔p swap for dual! */
    dp.n = n;
    dp.m = m;
    dp.p = p;
    dp.is_dual_pair = false;
    dp.condition_A = 0.0;
    return dp;
}

void duality_pair_free(duality_pair_t *dp)
{
    if (!dp) return;
    ss_system_free(&dp->primal);
    ss_system_free(&dp->dual);
    memset(dp, 0, sizeof(*dp));
}

/**
 * @brief Build the dual system from the primal.
 *
 * Dual map Φ: (A, B, C, D) → (A^T, C^T, B^T, D^T)
 *
 * This is the central operation in duality theory. After this,
 * the dual system can be used for observer design, Kalman filter
 * computation, and all dual analyses.
 */
int duality_pair_build(const ss_system_t *primal, duality_pair_t *dp)
{
    if (!primal || !dp) return -1;
    if (!ss_system_is_valid(primal)) return -2;

    /* Copy primal */
    ss_system_copy(primal, &dp->primal);

    /* Build dual: A_dual = A^T */
    mat_transpose(primal->n, primal->n, primal->A, dp->dual.A);

    /* B_dual = C^T  (input of dual = output transpose of primal) */
    mat_transpose(primal->p, primal->n, primal->C, dp->dual.B);

    /* C_dual = B^T  (output of dual = input transpose of primal) */
    mat_transpose(primal->n, primal->m, primal->B, dp->dual.C);

    /* D_dual = D^T */
    mat_transpose(primal->p, primal->m, primal->D, dp->dual.D);

    dp->dual.n = primal->n;
    dp->dual.m = primal->p;   /* Input dim of dual = output dim of primal */
    dp->dual.p = primal->m;   /* Output dim of dual = input dim of primal */

    dp->n = primal->n;
    dp->m = primal->m;
    dp->p = primal->p;

    dp->condition_A = mat_condition_number(primal->n, primal->A);
    dp->is_dual_pair = true;

    return 0;
}

/* ====================================================================
   L2: Duality Map Φ
   ==================================================================== */

duality_map_t duality_map_alloc(int n, int m, int p)
{
    duality_map_t dm;
    memset(&dm, 0, sizeof(dm));
    dm.input  = ss_system_alloc(n, m, p);
    dm.output = ss_system_alloc(n, p, m);
    dm.is_involution = false;
    dm.spectral_error = 0.0;
    dm.frob_norm_A = 0.0;
    return dm;
}

void duality_map_free(duality_map_t *dm)
{
    if (!dm) return;
    ss_system_free(&dm->input);
    ss_system_free(&dm->output);
    memset(dm, 0, sizeof(*dm));
}

/**
 * @brief Apply the duality map Φ to a system.
 *
 * Φ(Σ) = (A^T, C^T, B^T, D^T)
 *
 * This is the explicit computation of the adjoint system.
 * The involution property (Φ∘Φ = identity) is verified.
 */
int duality_map_apply(const ss_system_t *sys, duality_map_t *dm)
{
    if (!sys || !dm) return -1;
    if (!ss_system_is_valid(sys)) return -2;

    /* Save input */
    ss_system_copy(sys, &dm->input);

    /* Compute output = Φ(sys) */
    mat_transpose(sys->n, sys->n, sys->A, dm->output.A);
    mat_transpose(sys->p, sys->n, sys->C, dm->output.B);
    mat_transpose(sys->n, sys->m, sys->B, dm->output.C);
    mat_transpose(sys->p, sys->m, sys->D, dm->output.D);
    dm->output.n = sys->n;
    dm->output.m = sys->p;
    dm->output.p = sys->m;

    dm->frob_norm_A = mat_frobenius_norm(sys->n, sys->n, sys->A);

    /* Verify involution: Φ(Φ(Σ)) should equal Σ */
    /* Apply Φ twice and compare directly (not transpose) */
    ss_system_t tmp = ss_system_alloc(sys->n, sys->m, sys->p);
    if (tmp.n > 0) {
        duality_pair_t dp2 = duality_pair_alloc(sys->n, sys->p, sys->m);
        duality_pair_build(&dm->output, &dp2);

        /* dp2.dual should equal the original sys (Φ∘Φ = identity) */
        /* Check A_dual_dual == A (direct comparison, not transpose) */
        double diff_A = 0.0;
        for (int i = 0; i < sys->n * sys->n; i++) {
            double d = dp2.dual.A[i] - sys->A[i];
            diff_A += d * d;
        }
        diff_A = sqrt(diff_A);
        /* Also check B and C */
        double diff_B = 0.0, diff_C = 0.0;
        for (int i = 0; i < sys->n * sys->m; i++) {
            double d = dp2.dual.B[i] - sys->B[i];
            diff_B += d * d;
        }
        for (int i = 0; i < sys->p * sys->n; i++) {
            double d = dp2.dual.C[i] - sys->C[i];
            diff_C += d * d;
        }
        dm->is_involution = (diff_A < 1e-10 && diff_B < 1e-10 && diff_C < 1e-10);

        ss_system_free(&tmp);
        duality_pair_free(&dp2);
    }

    /* Spectral verification: eigenvalues of A and A^T are identical */
    double *eig_A_real = (double*)calloc((size_t)sys->n, sizeof(double));
    double *eig_A_imag = (double*)calloc((size_t)sys->n, sizeof(double));
    double *eig_At_real = (double*)calloc((size_t)sys->n, sizeof(double));
    double *eig_At_imag = (double*)calloc((size_t)sys->n, sizeof(double));

    if (eig_A_real && eig_At_real) {
        int max_iter = 1000;
        double tol = 1e-10;
        eigen_decompose(sys->n, sys->A, eig_A_real, eig_A_imag, &max_iter, tol);
        max_iter = 1000;
        eigen_decompose(sys->n, dm->output.A, eig_At_real, eig_At_imag, &max_iter, tol);

        /* Match eigenvalues via Hungarian-like greedy matching:
           Eigenvalues may come in different orders from the two QR runs.
           For each eigenvalue of A, find the closest eigenvalue of A^T. */
        dm->spectral_error = 0.0;
        int *matched = (int*)calloc((size_t)sys->n, sizeof(int));
        if (matched) {
            for (int i = 0; i < sys->n; i++) {
                double best_dist = INFINITY;
                int best_j = -1;
                for (int j = 0; j < sys->n; j++) {
                    if (matched[j]) continue;
                    double dr = eig_A_real[i] - eig_At_real[j];
                    double di = eig_A_imag[i] - eig_At_imag[j];
                    double d = sqrt(dr * dr + di * di);
                    if (d < best_dist) { best_dist = d; best_j = j; }
                }
                if (best_j >= 0) {
                    matched[best_j] = 1;
                    if (best_dist > dm->spectral_error)
                        dm->spectral_error = best_dist;
                }
            }
            free(matched);
        }
    }
    free(eig_A_real);
    free(eig_A_imag);
    free(eig_At_real);
    free(eig_At_imag);

    return 0;
}

/* ====================================================================
   L2: Controller-Observer Dual Verification
   ==================================================================== */

controller_observer_dual_t controller_observer_dual_alloc(int n, int m, int p)
{
    controller_observer_dual_t cod;
    memset(&cod, 0, sizeof(cod));
    cod.K = (double*)calloc((size_t)m * n, sizeof(double));
    cod.L = (double*)calloc((size_t)n * p, sizeof(double));
    cod.A_cl = (double*)calloc((size_t)n * n, sizeof(double));
    cod.A_obs = (double*)calloc((size_t)n * n, sizeof(double));
    cod.n = n; cod.m = m; cod.p = p;
    cod.dual_error = 0.0;
    cod.is_dual_verified = false;
    return cod;
}

void controller_observer_dual_free(controller_observer_dual_t *cod)
{
    if (!cod) return;
    free(cod->K);     cod->K = NULL;
    free(cod->L);     cod->L = NULL;
    free(cod->A_cl);  cod->A_cl = NULL;
    free(cod->A_obs); cod->A_obs = NULL;
    memset(cod, 0, sizeof(*cod));
}

/**
 * @brief Verify the controller-observer duality relation.
 *
 * If L is the observer gain for Σ = (A,B,C) with desired observer
 * poles, and K is the controller gain for Σ_d = (A^T, C^T, B^T)
 * with the same poles, then L should equal K^T.
 */
int controller_observer_dual_verify(controller_observer_dual_t *cod)
{
    if (!cod || !cod->K || !cod->L) return -1;

    /* Compute L_expected = K^T (the duality prediction) */
    double *K_trans = (double*)calloc((size_t)cod->n * cod->p, sizeof(double));
    if (!K_trans) return -2;

    /* Actually: if K is m×n for dual, L should be n×p */
    /* The duality says: observer gain L for primal = (feedback gain for dual)^T */
    double diff = 0.0;
    /* For SISO: compute L^T and compare with K */
    double *L_trans = (double*)calloc((size_t)cod->p * cod->n, sizeof(double));
    if (L_trans) {
        mat_transpose(cod->n, cod->p, cod->L, L_trans);
        /* L_trans is p×n, K is m×n — compare if m==p */
        if (cod->m == cod->p) {
            for (int i = 0; i < cod->m * cod->n; i++) {
                double d = L_trans[i] - cod->K[i];
                diff += d * d;
            }
        }
        free(L_trans);
    }

    cod->dual_error = sqrt(diff);
    cod->is_dual_verified = (cod->dual_error < 1e-8);
    free(K_trans);

    return 0;
}

/* ====================================================================
   L1: LQG Dual Pair Memory
   ==================================================================== */

lqg_dual_pair_t lqg_dual_pair_alloc(int n, int m, int p)
{
    lqg_dual_pair_t ldp;
    memset(&ldp, 0, sizeof(ldp));
    ldp.Q_lqr = (double*)calloc((size_t)n * n, sizeof(double));
    ldp.R_lqr = (double*)calloc((size_t)m * m, sizeof(double));
    ldp.K_lqr = (double*)calloc((size_t)m * n, sizeof(double));
    ldp.P_lqr = (double*)calloc((size_t)n * n, sizeof(double));
    ldp.W_kf  = (double*)calloc((size_t)n * n, sizeof(double));
    ldp.V_kf  = (double*)calloc((size_t)p * p, sizeof(double));
    ldp.L_kf  = (double*)calloc((size_t)n * p, sizeof(double));
    ldp.S_kf  = (double*)calloc((size_t)n * n, sizeof(double));
    ldp.n = n; ldp.m = m; ldp.p = p;
    ldp.algebraic_duality_gap = 0.0;
    ldp.is_dual_verified = false;
    return ldp;
}

void lqg_dual_pair_free(lqg_dual_pair_t *ldp)
{
    if (!ldp) return;
    free(ldp->Q_lqr); free(ldp->R_lqr);
    free(ldp->K_lqr); free(ldp->P_lqr);
    free(ldp->W_kf);  free(ldp->V_kf);
    free(ldp->L_kf);  free(ldp->S_kf);
    memset(ldp, 0, sizeof(*ldp));
}

/* ====================================================================
   L3: Adjoint Operator
   ==================================================================== */

adjoint_operator_t adjoint_operator_alloc(int n)
{
    adjoint_operator_t ao;
    memset(&ao, 0, sizeof(ao));
    ao.operator = (double*)calloc((size_t)n * n, sizeof(double));
    ao.adjoint  = (double*)calloc((size_t)n * n, sizeof(double));
    ao.n = n;
    ao.adjoint_error = 0.0;
    ao.is_self_adjoint = false;
    ao.is_skew_adjoint = false;
    return ao;
}

void adjoint_operator_free(adjoint_operator_t *ao)
{
    if (!ao) return;
    free(ao->operator); ao->operator = NULL;
    free(ao->adjoint);  ao->adjoint  = NULL;
    memset(ao, 0, sizeof(*ao));
}

/**
 * @brief Verify that adjoint equals transpose for Euclidean inner product.
 *
 * In a Hilbert space with inner product ⟨x, y⟩ = x^T y, the adjoint
 * of a linear operator A satisfies ⟨Ax, y⟩ = ⟨x, A*y⟩, which implies
 * A* = A^T (the matrix transpose).
 *
 * This function verifies: A_adjoint == A_operator^T and checks
 * self-adjoint and skew-adjoint properties.
 */
int adjoint_operator_verify(adjoint_operator_t *ao)
{
    if (!ao || !ao->operator || !ao->adjoint) return -1;

    int n = ao->n;
    double *AT = (double*)calloc((size_t)n * n, sizeof(double));
    if (!AT) return -2;

    mat_transpose(n, n, ao->operator, AT);

    /* Check: adjoint == A^T */
    double diff_sq = 0.0;
    for (int i = 0; i < n * n; i++) {
        double d = ao->adjoint[i] - AT[i];
        diff_sq += d * d;
    }
    ao->adjoint_error = sqrt(diff_sq);

    /* Self-adjoint check: A == A^T */
    double self_diff = 0.0;
    for (int i = 0; i < n * n; i++) {
        double d = ao->operator[i] - AT[i];
        self_diff += d * d;
    }
    ao->is_self_adjoint = (sqrt(self_diff) < 1e-10);

    /* Skew-adjoint check: A == -A^T */
    double skew_diff = 0.0;
    for (int i = 0; i < n * n; i++) {
        double d = ao->operator[i] + AT[i];
        skew_diff += d * d;
    }
    ao->is_skew_adjoint = (sqrt(skew_diff) < 1e-10);

    free(AT);
    return 0;
}

/* ====================================================================
   L3: Quadratic Form Analysis
   ==================================================================== */

quadratic_form_t quadratic_form_alloc(int n)
{
    quadratic_form_t qf;
    memset(&qf, 0, sizeof(qf));
    qf.P = (double*)calloc((size_t)n * n, sizeof(double));
    qf.gradient = (double*)calloc((size_t)n, sizeof(double));
    qf.hessian  = (double*)calloc((size_t)n * n, sizeof(double));
    qf.n = n;
    qf.is_positive_definite = false;
    qf.is_symmetric = false;
    qf.min_eigenvalue = 0.0;
    qf.condition_number = 0.0;
    return qf;
}

void quadratic_form_free(quadratic_form_t *qf)
{
    if (!qf) return;
    free(qf->P);        qf->P = NULL;
    free(qf->gradient); qf->gradient = NULL;
    free(qf->hessian);  qf->hessian = NULL;
    memset(qf, 0, sizeof(*qf));
}

/**
 * @brief Analyze a quadratic form V(x) = x^T P x.
 *
 * Computes:
 *   - Symmetry check: P == P^T
 *   - Positive definiteness via eigenvalue sign
 *   - Condition number κ(P)
 *   - Hessian = 2P (constant for quadratic forms)
 *   - Gradient structure: ∇V = 2P x
 */
int quadratic_form_analyze(quadratic_form_t *qf)
{
    if (!qf || !qf->P) return -1;

    int n = qf->n;

    /* Symmetry check */
    qf->is_symmetric = mat_is_symmetric(n, qf->P);

    /* Eigenvalues for positive definiteness check */
    double *eig_real = (double*)calloc((size_t)n, sizeof(double));
    double *eig_imag = (double*)calloc((size_t)n, sizeof(double));
    if (!eig_real || !eig_imag) {
        free(eig_real); free(eig_imag);
        return -2;
    }

    int max_iter = 500;
    double tol = 1e-10;
    eigen_decompose(n, qf->P, eig_real, eig_imag, &max_iter, tol);

    /* Check all eigenvalues are positive */
    bool all_positive = true;
    double min_ev = DBL_MAX, max_ev = 0.0;
    for (int i = 0; i < n; i++) {
        if (eig_real[i] < min_ev) min_ev = eig_real[i];
        if (eig_real[i] > max_ev) max_ev = eig_real[i];
        if (eig_real[i] <= 1e-12) all_positive = false;
    }
    qf->is_positive_definite = all_positive && qf->is_symmetric;
    qf->min_eigenvalue = min_ev;
    qf->condition_number = (min_ev > 1e-12) ? max_ev / min_ev : INFINITY;

    /* Hessian: ∇²(x^T P x) = P + P^T = 2P if symmetric */
    for (int i = 0; i < n * n; i++) {
        qf->hessian[i] = 2.0 * qf->P[i];
    }

    free(eig_real);
    free(eig_imag);
    return 0;
}
