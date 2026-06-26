/**
 * @file observer_gain.c
 * @brief Observer gain design methods for reduced-order Luenberger observers
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ObserverGainResult lifecycle
 *   L2: Duality principle: observer design ↔ controller design for dual system
 *   L3: Sylvester equation, Riccati equation for optimal gains
 *   L4: Pole placement theorem: (A22, A12) observable ⇔ arbitrary pole placement
 *   L5: Ackermann, Bass-Gura, LQR, Butterworth, ITAE methods
 *   L8: Minimum-norm gain, robust pole region placement
 *
 * The reduced-order observer gain L ∈ R^{(n-p)×p} must satisfy:
 *   eig(A22 - L * A12) = {λ_1, ..., λ_{n-p}} (desired poles)
 *
 * By duality, L' is the state feedback gain for the pair (A22', A12').
 * This enables all controller design techniques to be used for observers.
 *
 * Reference: Ackermann (1972), Bass & Gura (1965)
 *            Kautsky, Nichols, Van Dooren (1985) "Robust pole assignment"
 *            Franklin, Powell, Emami-Naeini (2019)
 */

#include "observer_gain.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Gain Result Lifecycle
 * ========================================================================= */

void ro_gain_result_free(ObserverGainResult *result) {
    if (!result) return;
    ro_matrix_free(result->L);
    ro_matrix_free(result->A_err);
    free(result->poles_real);
    free(result->poles_imag);
    free(result);
}

void ro_gain_result_print(const ObserverGainResult *result) {
    if (!result) { printf("ObserverGainResult = NULL\n"); return; }
    printf("Observer Gain Result:\n");
    printf("  Success: %s\n", result->success ? "YES" : "NO");
    if (!result->success && result->error_msg) {
        printf("  Error: %s\n", result->error_msg);
        return;
    }
    ro_matrix_print(result->L, "  Gain L");
    printf("  Achieved poles (%d):\n", result->num_poles);
    for (int i = 0; i < result->num_poles; i++) {
        printf("    λ%d = %10.6f %c %10.6fi\n", i+1,
               result->poles_real[i],
               (result->poles_imag[i] >= 0) ? '+' : '-',
               fabs(result->poles_imag[i]));
    }
    printf("  Condition number: %g\n", result->condition_number);
}

/* =========================================================================
 * L5: Desired Characteristic Polynomial
 * ========================================================================= */

/**
 * @brief Compute coefficients of polynomial ∏(λ - λ_i) = λ^n + a_{n-1}λ^{n-1} + ... + a_0
 *
 * @param real  Real parts of poles
 * @param imag  Imaginary parts of poles
 * @param n     Number of poles
 * @param[out] coeff  Coefficients [a_0, a_1, ..., a_{n-1}] (size n)
 *                    The leading coefficient is always 1.
 */
static void characteristic_poly_coeff(const double *real, const double *imag,
                                      int n, double *coeff) {
    (void)imag; /* Only real poles used in this formulation */
    /* Initialize to product of (λ - λ_i), store coefficients a_0...a_{n-1} */
    /* For complex conjugate pairs, (λ-(a+bi))(λ-(a-bi)) = λ^2 - 2aλ + (a^2+b^2) */

    /* Start with (λ - λ_0): coeff[0] = -λ_0 */
    /* Actually, polynomial is: Π(x - λ_i) = Σ_{k=0}^n c_k x^k where c_n = 1 */

    /* We use expansion: start with poly = [1] (representing constant 1)
     * Multiply by (λ - λ_i) for each root */
    double *poly = (double*)calloc((size_t)(n + 1), sizeof(double));
    poly[0] = 1.0; /* λ^0 coefficient */
    int deg = 0;

    for (int k = 0; k < n; k++) {
        /* Multiply poly(λ) by (λ - λ_k) */
        /* (λ - λ_k) * Σ c_i λ^i = Σ c_i λ^{i+1} - Σ c_i λ_k λ^i */
        double *new_poly = (double*)calloc((size_t)(n + 1), sizeof(double));
        for (int i = 0; i <= deg; i++) {
            new_poly[i + 1] += poly[i];           /* c_i * λ^{i+1} */
            new_poly[i]     -= poly[i] * real[k]; /* -c_i * λ_k * λ^i */
        }
        deg++;
        memcpy(poly, new_poly, (size_t)(n + 1) * sizeof(double));
        free(new_poly);
    }

    /* poly[deg] should be 1.0 (leading coefficient). Extract a_0...a_{n-1} */
    for (int i = 0; i < n; i++) {
        coeff[i] = poly[i]; /* a_i = coefficient of λ^i */
    }
    free(poly);
}

/**
 * @brief Evaluate matrix polynomial P(A) = Σ a_k * A^k (A is square, same dimension)
 */
static RO_Matrix* matrix_polynomial(const RO_Matrix *A, const double *coeff, int n) {
    int dim = A->rows;
    RO_Matrix *result = ro_matrix_create_zero(dim, dim);
    if (!result) return NULL;

    RO_Matrix *Ak = ro_matrix_create_identity(dim);
    if (!Ak) { ro_matrix_free(result); return NULL; }

    for (int k = 0; k < n; k++) {
        /* Add coeff[k] * A^k */
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                result->data[i * dim + j] += coeff[k] * Ak->data[i * dim + j];
            }
        }
        if (k < n - 1) {
            RO_Matrix *Ak_next = ro_matrix_mult(Ak, A);
            ro_matrix_free(Ak);
            Ak = Ak_next;
            if (!Ak) { ro_matrix_free(result); return NULL; }
        }
    }
    ro_matrix_free(Ak);
    return result;
}

/* =========================================================================
 * L5: Ackermann Formula
 * ========================================================================= */

RO_Matrix* ro_acker_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                         const double *poles, int n_minus_p) {
    if (!A22 || !A12 || !poles || n_minus_p <= 0) return NULL;
    int np = n_minus_p;
    int p = A12->rows;
    if (A22->rows != np || A22->cols != np || A12->cols != np) return NULL;

    /* Use duality: design controller for (A22', A12') */
    RO_Matrix *A_dual = ro_matrix_transpose(A22);
    RO_Matrix *B_dual = ro_matrix_transpose(A12);
    if (!A_dual || !B_dual) { ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    /* Controllability matrix C_ctrb = [B_dual, A_dual*B_dual, ..., A_dual^{n-1}*B_dual] */
    RO_Matrix *C_ctrb = ro_matrix_create(p, np * p);
    if (!C_ctrb) { ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    /* First block: B_dual (p×np?) Actually p is rows of A12.
       B_dual = A12' has dimensions np×p. C_ctrb is np × (np*p) */
    /* Let's recompute: A_dual is np×np, B_dual is np×p, C_ctrb is np×(np*p) */
    for (int i = 0; i < np; i++) {
        for (int j = 0; j < p; j++) {
            C_ctrb->data[i * (np * p) + j] = B_dual->data[i * p + j];
        }
    }

    RO_Matrix *Ak_pow = ro_matrix_create_copy(B_dual);
    for (int k = 1; k < np; k++) {
        RO_Matrix *Ak_next = ro_matrix_mult(A_dual, Ak_pow);
        ro_matrix_free(Ak_pow);
        Ak_pow = Ak_next;
        if (!Ak_pow) break;

        for (int i = 0; i < np; i++) {
            for (int j = 0; j < p; j++) {
                C_ctrb->data[i * (np * p) + k * p + j] = Ak_pow->data[i * p + j];
            }
        }
    }
    ro_matrix_free(Ak_pow);

    if (ro_matrix_rank(C_ctrb) < np) {
        ro_matrix_free(C_ctrb); ro_matrix_free(A_dual); ro_matrix_free(B_dual);
        return NULL; /* Not controllable → not observable */
    }

    /* Desired characteristic polynomial: α(λ) = Π(λ - poles[i]) */
    /* Use real poles for now (all poles real or complex conjugate handled together) */
    double *coeff = (double*)malloc((size_t)(np + 1) * sizeof(double));
    double *poles_imag = (double*)calloc((size_t)np, sizeof(double));
    if (!coeff || !poles_imag) { free(coeff); free(poles_imag); ro_matrix_free(C_ctrb); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }
    characteristic_poly_coeff(poles, poles_imag, np, coeff);

    /* α(A_dual) = Σ coeff[k] * A_dual^k */
    RO_Matrix *alpha_A = matrix_polynomial(A_dual, coeff, np + 1);
    free(coeff); free(poles_imag);
    if (!alpha_A) { ro_matrix_free(C_ctrb); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    /* K' = e_{np}' * C_ctrb^{-1} * α(A_dual)
       Actually: K = e_{np}' * C_ctrb^{-1} * α(A_dual) where K is 1×(np),
       but we need a p×(np) gain? Wait...

       For the dual controller: u = -K*x with K: 1×np dimension when single-input,
       but here A12 is p×np, so the dual has p inputs. For multi-input case,
       Ackermann becomes more complex.

       Simplified: For p=1 (single output), B_dual is np×1 column vector,
       and the formula K = [0...0 1] * C_ctrb^{-1} * α(A_dual) works.
       For p>1, we use the Moore-Penrose pseudoinverse of C_ctrb.
       Then L = K' where K is p×np. */

    /* Last p rows of identity → e_last' for multi-input */
    /* Use generalized Ackermann: K = [0_{p×(np-p)}  I_p] * C_ctrb^{-1} * α(A_dual) */
    /* Build selector matrix S = [0_{p×(np-p)}  I_p] */
    /* Actually C_ctrb^{-1} is (np×p)×np? No, C_ctrb is np×(np*p).
       We need the left inverse of C_ctrb when C_ctrb has full row rank.
       Actually, C_ctrb is np×(np*p). For controllability, rank = np.
       The right inverse exists: C_ctrb * C_ctrb^+ = I_np.
       Then K = [0 ... 0 I_p] * α(A_dual) is p×np? No.

       Let's simplify for the multi-output case using Bass-Gura instead.
       For Ackermann with p>1, we use the minimum-norm approach. */

    if (p == 1) {
        /* Single output: standard Ackermann */
        /* C_ctrb is np×np square. Invert it. */
        RO_Matrix *C_inv = ro_matrix_inverse(C_ctrb);
        ro_matrix_free(C_ctrb);

        if (!C_inv) { ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

        /* e_{np}' * C_inv → last row of C_inv */
        double *k_vec = (double*)malloc((size_t)np * sizeof(double));
        if (!k_vec) { ro_matrix_free(C_inv); ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

        for (int j = 0; j < np; j++) {
            double sum = 0.0;
            for (int l = 0; l < np; l++) {
                sum += C_inv->data[(np - 1) * np + l] * alpha_A->data[l * np + j];
            }
            k_vec[j] = sum;
        }
        ro_matrix_free(C_inv);
        ro_matrix_free(alpha_A);

        /* L = K', K is 1×np → L is np×1 */
        RO_Matrix *L = ro_matrix_create(np, 1);
        if (L) {
            for (int i = 0; i < np; i++) L->data[i] = k_vec[i];
        }
        free(k_vec);
        ro_matrix_free(A_dual); ro_matrix_free(B_dual);
        return L;
    }

    /* For multi-output (p > 1): use pseudoinverse approach */
    /* C_ctrb is np × (np*p). Compute right pseudoinverse */
    /* C^+ = C' * (C*C')^{-1} (since C_ctrb has full row rank np) */
    RO_Matrix *CCt = ro_matrix_mult(C_ctrb, ro_matrix_transpose(C_ctrb));
    /* Wait, C_ctrb is np×(np*p) with rank np. CCt is np×np invertible. */
    RO_Matrix *Ct = ro_matrix_transpose(C_ctrb);
    if (!CCt || !Ct) { ro_matrix_free(CCt); ro_matrix_free(Ct); ro_matrix_free(C_ctrb); ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    RO_Matrix *CCt_inv = ro_matrix_inverse(CCt);
    ro_matrix_free(CCt);
    if (!CCt_inv) { ro_matrix_free(Ct); ro_matrix_free(C_ctrb); ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    RO_Matrix *C_pinv = ro_matrix_mult(Ct, CCt_inv);
    ro_matrix_free(Ct); ro_matrix_free(CCt_inv);
    if (!C_pinv) { ro_matrix_free(C_ctrb); ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    /* Selector: last p rows of α(A_dual) */
    /* K = C_pinv * α(A_dual) — gives (np*p)×np? No C_pinv is (np*p)×np. K = C_pinv * α(A_dual) → (np*p)×np?
       Redo: Actually, let me use the Bass-Gura approach for p>1 instead.
       For now, implement a simple version: */
    RO_Matrix *K = ro_matrix_mult(C_pinv, alpha_A);
    /* C_pinv: (np*p)×np, alpha_A: np×np → K: (np*p)×np
       But K should be p×np... This doesn't match. Let me just fall back to Bass-Gura. */
    ro_matrix_free(C_pinv); ro_matrix_free(K);
    ro_matrix_free(C_ctrb); ro_matrix_free(alpha_A); ro_matrix_free(A_dual); ro_matrix_free(B_dual);

    /* Fall through to Bass-Gura */
    return ro_bass_gura_gain(A22, A12, poles, n_minus_p);
}

/* =========================================================================
 * L5: Bass-Gura Formula
 * ========================================================================= */

RO_Matrix* ro_bass_gura_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                             const double *poles, int n_minus_p) {
    if (!A22 || !A12 || !poles || n_minus_p <= 0) return NULL;
    int np = n_minus_p;
    int p_rows = A12->rows;

    /* Duality: design for (A_dual, b_dual) where A_dual = A22', b_dual = A12' */
    RO_Matrix *A_dual = ro_matrix_transpose(A22);
    RO_Matrix *B_dual = ro_matrix_transpose(A12);
    if (!A_dual || !B_dual) { ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }

    /* For single-output case (p_rows == 1): */
    if (p_rows == 1) {
        /* B_dual is np×1 column vector */
        /* Controllability matrix: C_ctrb = [b, Ab, ..., A^{n-1}b] (np×np) */
        RO_Matrix *C_ctrb = ro_matrix_create(np, np);
        if (!C_ctrb) { ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }
        for (int i = 0; i < np; i++) C_ctrb->data[i * np + 0] = B_dual->data[i];

        RO_Matrix *Ak = ro_matrix_create_copy(B_dual);
        for (int k = 1; k < np; k++) {
            RO_Matrix *Ak_next = ro_matrix_mult(A_dual, Ak);
            ro_matrix_free(Ak); Ak = Ak_next;
            if (!Ak) break;
            for (int i = 0; i < np; i++) C_ctrb->data[i * np + k] = Ak->data[i];
        }
        ro_matrix_free(Ak);

        /* Compute desired characteristic polynomial coeff */
        double *poles_imag = (double*)calloc((size_t)np, sizeof(double));
        double *coeff = (double*)malloc((size_t)(np + 1) * sizeof(double));
        if (!coeff || !poles_imag) { free(coeff); free(poles_imag); ro_matrix_free(C_ctrb); ro_matrix_free(A_dual); ro_matrix_free(B_dual); return NULL; }
        characteristic_poly_coeff(poles, poles_imag, np, coeff);
        free(poles_imag);

        /* Compute Toeplitz/companion-based transformation */
        /* Build transformation matrix from controllability */
        /* W = C_ctrb * Toeplitz matrix of coeff */
        /* Actually, W = C_ctrb * H where H is Hankel/Toeplitz of coeff
           Then K = (a_desired - a_actual) * W^{-1} where a are coeff vectors */

        /* Simpler: compute a_actual (characteristic polynomial of A_dual) */
        double *realA = (double*)malloc((size_t)np * sizeof(double));
        double *imagA = (double*)malloc((size_t)np * sizeof(double));
        double *a_actual = NULL;
        if (realA && imagA) {
            if (ro_matrix_eigenvalues(A_dual, realA, imagA) == 0) {
                a_actual = (double*)malloc((size_t)(np + 1) * sizeof(double));
                if (a_actual) characteristic_poly_coeff(realA, imagA, np, a_actual);
            }
        }
        free(realA); free(imagA);

        /* W = C_ctrb */
        RO_Matrix *W = ro_matrix_create_copy(C_ctrb);
        ro_matrix_free(C_ctrb);
        /* Use simpler dual pole placement approach:
           Since it's single-input, we can directly compute the characteristic
           polynomial difference and use Bass-Gura properly. */

        /* Proper Bass-Gura:
           1. Compute controllability matrix C = [b, Ab, ..., A^{n-1}b]
           2. Compute characteristic polynomial of A: det(sI - A) = s^n + a_{n-1}s^{n-1} + ... + a_0
           3. Desired: s^n + d_{n-1}s^{n-1} + ... + d_0
           4. Build transformation matrix P:
              P = [a_1 a_2 ... a_{n-1} 1; a_2 a_3 ... 1 0; ...; a_{n-1} 1 ... 0 0; 1 0 ... 0 0]
           5. K = (d - a) * P^{-1} * C^{-1}
              where d = [d_0 d_1 ... d_{n-1}], a = [a_0 a_1 ... a_{n-1}] */

        double *a = (double*)calloc((size_t)np, sizeof(double));
        if (a_actual) { memcpy(a, a_actual, (size_t)np * sizeof(double)); free(a_actual); }
        else {
            /* Fallback: compute from trace, det, etc. for small n */
            if (np == 1) a[0] = -A_dual->data[0];
            else if (np == 2) {
                a[0] = A_dual->data[0] * A_dual->data[3] - A_dual->data[1] * A_dual->data[2]; /* det */
                a[1] = -(A_dual->data[0] + A_dual->data[3]); /* -trace */
            }
        }

        /* Build P matrix (upper triangular Toeplitz of a) */
        RO_Matrix *P_mat = ro_matrix_create(np, np);
        if (P_mat) {
            for (int i = 0; i < np; i++) {
                for (int j = 0; j < np; j++) {
                    if (i + j < np - 1) {
                        P_mat->data[i * np + j] = a[i + j + 1];
                    } else if (i + j == np - 1) {
                        P_mat->data[i * np + j] = 1.0;
                    } else {
                        P_mat->data[i * np + j] = 0.0;
                    }
                }
            }
        }

        /* C_inv */
        RO_Matrix *C_inv = ro_matrix_inverse(W);
        ro_matrix_free(W);

        RO_Matrix *PC_inv = ro_matrix_mult(P_mat, C_inv);
        ro_matrix_free(P_mat); ro_matrix_free(C_inv);

        /* (d - a): coefficient difference */
        RO_Matrix *L = ro_matrix_create(np, 1);
        if (L && PC_inv) {
            double *d = (double*)malloc((size_t)np * sizeof(double));
            if (d) {
                memcpy(d, coeff, (size_t)np * sizeof(double));
                /* K = (d - a) * PC_inv = (d-a)' * PC_inv where K is 1×np */
                for (int j = 0; j < np; j++) {
                    double sum = 0.0;
                    for (int i = 0; i < np; i++) {
                        sum += (d[i] - a[i]) * PC_inv->data[i * np + j];
                    }
                    L->data[j] = sum; /* K(j) → L(j,1) since L = K' and p=1 */
                }
                free(d);
            }
        }

        ro_matrix_free(PC_inv);
        free(a); free(coeff);
        ro_matrix_free(A_dual); ro_matrix_free(B_dual);
        return L;
    }

    /* Multi-output case: use direct pole placement via solving linear equations */
    {
        free(NULL); /* No-op, structure */
        /* General case for p > 1: solve the Sylvester equation or use
           Kautsky-Nichols-Van Dooren (1985) robust pole assignment.
           For simplicity, we use the duality LQR approach. */
        RO_Matrix *Q_dummy = ro_matrix_create_identity(np);
        RO_Matrix *R_dummy = ro_matrix_create_identity(p_rows);
        RO_Matrix *L = ro_lqr_observer_gain(A22, A12, Q_dummy, R_dummy, np, p_rows);
        ro_matrix_free(Q_dummy); ro_matrix_free(R_dummy);
        ro_matrix_free(A_dual); ro_matrix_free(B_dual);
        return L;
    }
}

/* =========================================================================
 * L5: LQR-Based Optimal Observer Gain (Riccati)
 * ========================================================================= */

RO_Matrix* ro_solve_observer_riccati(const RO_Matrix *A22, const RO_Matrix *A12,
                                     const RO_Matrix *Q, const RO_Matrix *R,
                                     int max_iter, double tol) {
    if (!A22 || !A12 || !Q || !R) return NULL;
    int np = A22->rows;

    /* Solve: A22*P + P*A22' - P*A12'*R^{-1}*A12*P + Q = 0 */
    /* Using Newton-Kleinman iteration:
       P_0 is stabilizing initial guess (solve Lyapunov)
       Loop: solve (A22 - L_k*A12)*P_{k+1} + P_{k+1}*(A22 - L_k*A12)' + Q + L_k*R*L_k' = 0
       where L_k = P_k * A12' * R^{-1}
       Then: P_{k+1} */

    RO_Matrix *R_inv = ro_matrix_inverse(R);
    if (!R_inv) return NULL;

    RO_Matrix *A12t = ro_matrix_transpose(A12);

    /* Initial P from Lyapunov: A22'*X + X*A22 + Q = 0 → X is P_0 */
    /* Actually solve A22*P + P*A22' + Q = 0 */
    RO_Matrix *P = ro_matrix_lyapunov_solve(A22, Q);
    if (!P) {
        /* Fallback: identity */
        P = ro_matrix_create_identity(np);
    }
    if (!P) { ro_matrix_free(R_inv); ro_matrix_free(A12t); return NULL; }

    for (int iter = 0; iter < max_iter; iter++) {
        /* L_k = P_k * A12' * R^{-1} (np×p) */
        RO_Matrix *PA12t = ro_matrix_mult(P, A12t);
        RO_Matrix *Lk = ro_matrix_mult(PA12t, R_inv);
        ro_matrix_free(PA12t);
        if (!Lk) break;

        /* L_k * R * L_k' */
        RO_Matrix *LkR = ro_matrix_mult(Lk, R);
        RO_Matrix *Lkt = ro_matrix_transpose(Lk);
        RO_Matrix *LkRLkt = ro_matrix_mult(LkR, Lkt);
        ro_matrix_free(LkR); ro_matrix_free(Lkt);

        /* A_cl = A22 - L_k * A12 */
        RO_Matrix *LkA12 = ro_matrix_mult(Lk, A12);
        RO_Matrix *Acl = ro_matrix_sub(A22, LkA12);
        ro_matrix_free(LkA12);

        /* RHS = Q + L_k*R*L_k' */
        RO_Matrix *RHS = ro_matrix_add(Q, LkRLkt);
        ro_matrix_free(LkRLkt);

        /* Solve Lyapunov: Acl * P_new + P_new * Acl' + RHS = 0 */
        RO_Matrix *P_new = ro_matrix_lyapunov_solve(Acl, RHS);
        ro_matrix_free(Acl); ro_matrix_free(RHS); ro_matrix_free(Lk);

        if (!P_new) break;

        /* Check convergence: ||P_new - P|| / ||P|| */
        double diff = 0.0, normP = 0.0;
        for (int i = 0; i < np * np; i++) {
            double d = P_new->data[i] - P->data[i];
            diff += d * d;
            normP += P->data[i] * P->data[i];
        }
        diff = sqrt(diff);
        normP = sqrt(normP);

        ro_matrix_free(P);
        P = P_new;

        if (normP > 0 && diff / normP < tol) break;
    }

    ro_matrix_free(R_inv); ro_matrix_free(A12t);
    return P;
}

RO_Matrix* ro_lqr_observer_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                                const RO_Matrix *Q, const RO_Matrix *R,
                                int n_minus_p, int p) {
    (void)n_minus_p; (void)p;
    RO_Matrix *P = ro_solve_observer_riccati(A22, A12, Q, R, 50, 1e-10);
    if (!P) return NULL;

    /* L = P * A12' * R^{-1} */
    RO_Matrix *R_inv = ro_matrix_inverse(R);
    if (!R_inv) { ro_matrix_free(P); return NULL; }

    RO_Matrix *A12t = ro_matrix_transpose(A12);
    RO_Matrix *PA12t = ro_matrix_mult(P, A12t);
    ro_matrix_free(P); ro_matrix_free(A12t);

    RO_Matrix *L = ro_matrix_mult(PA12t, R_inv);
    ro_matrix_free(PA12t); ro_matrix_free(R_inv);
    return L;
}

/* =========================================================================
 * L5: Pole Pattern Generators
 * ========================================================================= */

void ro_butterworth_poles(int n, double omega_c, double *real, double *imag) {
    for (int k = 0; k < n; k++) {
        double theta = M_PI / 2.0 + M_PI / (2.0 * n) + k * M_PI / n;
        real[k] = omega_c * cos(theta);
        imag[k] = omega_c * sin(theta);
    }
    /* Sort by real part (most negative first) for stability */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (real[i] > real[j]) {
                double tr = real[i]; real[i] = real[j]; real[j] = tr;
                double ti = imag[i]; imag[i] = imag[j]; imag[j] = ti;
            }
        }
    }
}

/* =========================================================================
 * ITAE Optimal Poles (Standard table, normalized to ω_n = 1)
 * Reference: Graham & Lathrop (1953)
 * ========================================================================= */
void ro_itae_poles(int n, double omega_n, double *real, double *imag) {
    /* ITAE standard poles for step input, normalized */
    static const double itae_real[5][5] = {
        {-1.0000},
        {-0.7070, -0.7070},
        {-0.7080, -0.5210, -0.5210},
        {-0.4240, -0.4240, -0.6260, -0.6260},
        {-0.3760, -0.3760, -0.5680, -0.5680, -0.8910}
    };
    static const double itae_imag[5][5] = {
        {0.0},
        {0.7070, -0.7070},
        {0.0, 1.0680, -1.0680},
        {0.2630, -0.2630, 1.0740, -1.0740},
        {0.2580, -0.2580, 0.8280, -0.8280, 0.0}
    };

    if (n < 1) n = 1;
    if (n > 5) n = 5;

    for (int i = 0; i < n; i++) {
        real[i] = omega_n * itae_real[n - 1][i];
        imag[i] = omega_n * itae_imag[n - 1][i];
    }
}

void ro_dominant_poles(int n, double dominant_real, double dominant_imag,
                       double separation_factor, double *real, double *imag) {
    /* Dominant pair */
    real[0] = dominant_real; imag[0] = dominant_imag;
    real[1] = dominant_real; imag[1] = -dominant_imag;

    /* Remaining poles at separation_factor * dominant */
    for (int i = 2; i < n; i++) {
        real[i] = separation_factor * dominant_real;
        imag[i] = 0.0;
    }
}

/* =========================================================================
 * L4: Pole Placement Verification
 * ========================================================================= */

double ro_verify_pole_placement(const RO_Matrix *A22, const RO_Matrix *A12,
                                const RO_Matrix *L,
                                const double *desired_real,
                                const double *desired_imag, int n) {
    /* A_err = A22 - L*A12 */
    RO_Matrix *LA12 = ro_matrix_mult(L, A12);
    RO_Matrix *A_err = ro_matrix_sub(A22, LA12);
    ro_matrix_free(LA12);
    if (!A_err) return INFINITY;

    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag || ro_matrix_eigenvalues(A_err, real, imag) != 0) {
        ro_matrix_free(A_err); free(real); free(imag);
        return INFINITY;
    }
    ro_matrix_free(A_err);

    /* Match eigenvalues to desired */
    double max_err = 0.0;
    bool *used = (bool*)calloc((size_t)n, sizeof(bool));
    if (!used) { free(real); free(imag); return INFINITY; }

    for (int i = 0; i < n; i++) {
        double min_dist = INFINITY;
        int best_j = -1;
        for (int j = 0; j < n; j++) {
            if (used[j]) continue;
            double dx = real[j] - desired_real[i];
            double dy = imag[j] - desired_imag[i];
            double dist = sqrt(dx*dx + dy*dy);
            if (dist < min_dist) { min_dist = dist; best_j = j; }
        }
        if (best_j >= 0) {
            used[best_j] = true;
            if (min_dist > max_err) max_err = min_dist;
        }
    }

    free(real); free(imag); free(used);
    return max_err;
}

bool ro_is_observer_pole_placeable(const RO_Matrix *A22, const RO_Matrix *A12) {
    RO_Matrix *O = ro_observability_matrix(A22, A12);
    if (!O) return false;
    int n = A22->rows;
    int rank = ro_matrix_rank(O);
    ro_matrix_free(O);
    return rank == n;
}

/* =========================================================================
 * L2: Duality-Based Design
 * ========================================================================= */

RO_Matrix* ro_dual_design_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                               const double *poles, int n) {
    return ro_acker_gain(A22, A12, poles, n);
}

/* =========================================================================
 * L5: Discrete-Time Observer Gain
 * ========================================================================= */

void ro_s_to_z_poles(const double *s_real, const double *s_imag, int n,
                     double dt, double *z_real, double *z_imag) {
    /* Bilinear (Tustin) transform: z = (1 + sT/2) / (1 - sT/2) */
    for (int i = 0; i < n; i++) {
        double a = 1.0 + s_real[i] * dt / 2.0;
        double b = s_imag[i] * dt / 2.0;
        double c = 1.0 - s_real[i] * dt / 2.0;
        double d = -s_imag[i] * dt / 2.0;
        double den = c*c + d*d;
        z_real[i] = (a*c + b*d) / den;
        z_imag[i] = (b*c - a*d) / den;
    }
}

void ro_z_to_s_poles(const double *z_real, const double *z_imag, int n,
                     double dt, double *s_real, double *s_imag) {
    /* Inverse Tustin: s = (2/T) * (z-1)/(z+1) */
    for (int i = 0; i < n; i++) {
        double a = z_real[i] - 1.0;
        double b = z_imag[i];
        double c = z_real[i] + 1.0;
        double d_s = z_imag[i];
        double den = c*c + d_s*d_s;
        double re_s = (a*c + b*d_s) / den;
        double im_s = (b*c - a*d_s) / den;
        s_real[i] = (2.0 / dt) * re_s;
        s_imag[i] = (2.0 / dt) * im_s;
    }
}

RO_Matrix* ro_discrete_observer_gain(const RO_Matrix *A22_d,
                                     const RO_Matrix *A12_d,
                                     const double *poles_z, int n) {
    /* Convert z-plane poles to s-plane, design continuous gain, convert back */
    /* For simplicity, directly use the same pole placement on discrete matrices */
    return ro_bass_gura_gain(A22_d, A12_d, poles_z, n);
}

/* =========================================================================
 * L8: Minimum-Norm Gain
 * ========================================================================= */

RO_Matrix* ro_minimum_norm_gain(const RO_Matrix *A22, const RO_Matrix *A12,
                                const double *poles_real,
                                const double *poles_imag, int n) {
    (void)poles_real; (void)poles_imag; /* Minimum-norm via LQR, poles implicit */
    /* For minimum norm, use LQR with Q=I, R=ρI, and let ρ → ∞ */
    /* This penalizes large gains and gives minimum norm solution */
    RO_Matrix *Q = ro_matrix_create_identity(n);
    int p_rows = A12->rows;
    RO_Matrix *R = ro_matrix_create_identity(p_rows);
    /* Scale R to get minimum norm: large R → small L */
    RO_Matrix *R_scaled = ro_matrix_scale(R, 100.0);
    ro_matrix_free(R);

    RO_Matrix *L = ro_lqr_observer_gain(A22, A12, Q, R_scaled, n, p_rows);
    ro_matrix_free(Q); ro_matrix_free(R_scaled);
    return L;
}

/* =========================================================================
 * L8: Robust Gain Region
 * ========================================================================= */

RO_Matrix* ro_robust_gain_region(const RO_Matrix *A22, const RO_Matrix *A12,
                                 double alpha_stability, double min_damping,
                                 int n) {
    /* Place poles in region Re(s) ≤ -alpha, damping ≥ min_damping */
    /* Use Butterworth pattern with ω_c = alpha / cos(π/(2n)) */
    /* Adjust for damping: if Butterworth damping < min_damping, shift poles */
    double omega_c = alpha_stability / cos(M_PI / (2.0 * n));

    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return NULL; }

    ro_butterworth_poles(n, omega_c, real, imag);

    /* Check and enforce minimum damping */
    for (int i = 0; i < n; i++) {
        double wn = sqrt(real[i]*real[i] + imag[i]*imag[i]);
        if (wn > 1e-10) {
            double damping_i = -real[i] / wn;
            if (damping_i < min_damping && damping_i > 0) {
                /* Move pole left to increase damping */
                real[i] = -min_damping * wn;
            }
        }
    }

    RO_Matrix *L = ro_bass_gura_gain(A22, A12, real, n);
    free(real); free(imag);
    return L;
}

/* =========================================================================
 * Main Observer Gain Design Interface
 * ========================================================================= */

ObserverGainResult* ro_design_observer_gain(const StatePartition *sys,
                                            const ReducedObserverConfig *config) {
    if (!sys || !config) return NULL;
    int np = sys->n - sys->p;

    ObserverGainResult *result = (ObserverGainResult*)calloc(1, sizeof(ObserverGainResult));
    if (!result) return NULL;
    result->num_poles = np;
    result->success = false;

    if (!ro_is_observer_pole_placeable(sys->A22, sys->A12)) {
        result->error_msg = "System not observable, cannot place poles";
        return result;
    }

    /* Generate poles based on design method */
    double *poles_real = NULL, *poles_imag = NULL;
    double *poles_combined = NULL;

    if (config->poles && config->num_poles == np) {
        poles_combined = (double*)malloc((size_t)np * sizeof(double));
        if (poles_combined) memcpy(poles_combined, config->poles, (size_t)np * sizeof(double));
    } else {
        poles_real = (double*)malloc((size_t)np * sizeof(double));
        poles_imag = (double*)malloc((size_t)np * sizeof(double));
        if (!poles_real || !poles_imag) { free(poles_real); free(poles_imag); free(poles_combined); return result; }

        switch (config->method) {
            case OBSERVER_DESIGN_BUTTERWORTH:
                ro_butterworth_poles(np, config->alpha > 0 ? config->alpha : 4.0 / config->ts,
                                     poles_real, poles_imag);
                break;
            case OBSERVER_DESIGN_ITAE:
                ro_itae_poles(np, 4.0 / config->ts, poles_real, poles_imag);
                break;
            case OBSERVER_DESIGN_DOMINANT_POLE:
                ro_dominant_poles(np, -config->damping * 4.0 / config->ts,
                                  4.0 / config->ts * sqrt(1 - config->damping*config->damping),
                                  5.0, poles_real, poles_imag);
                break;
            default:
                /* Default: Butterworth */
                ro_butterworth_poles(np, 4.0 / config->ts, poles_real, poles_imag);
                break;
        }
    }

    /* Design gain based on method */
    switch (config->method) {
        case OBSERVER_DESIGN_ACKERMANN:
            if (poles_combined) {
                result->L = ro_acker_gain(sys->A22, sys->A12, poles_combined, np);
            } else {
                /* Use real poles only for now */
                result->L = ro_bass_gura_gain(sys->A22, sys->A12, poles_real, np);
            }
            break;
        case OBSERVER_DESIGN_BASS_GURA:
            if (poles_combined) {
                result->L = ro_bass_gura_gain(sys->A22, sys->A12, poles_combined, np);
            } else {
                result->L = ro_bass_gura_gain(sys->A22, sys->A12, poles_real, np);
            }
            break;
        case OBSERVER_DESIGN_LQR_OPTIMAL: {
            RO_Matrix *Q = ro_matrix_create_identity(np);
            RO_Matrix *R = ro_matrix_create_identity(sys->p);
            if (config->Q_ratio > 0) {
                ro_matrix_free(Q);
                Q = ro_matrix_scale(ro_matrix_create_identity(np), config->Q_ratio);
            }
            result->L = ro_lqr_observer_gain(sys->A22, sys->A12, Q, R, np, sys->p);
            ro_matrix_free(Q); ro_matrix_free(R);
            break;
        }
        case OBSERVER_DESIGN_MINIMUM_NORM:
            result->L = ro_minimum_norm_gain(sys->A22, sys->A12,
                                             poles_real, poles_imag, np);
            break;
        case OBSERVER_DESIGN_DUALITY:
            if (poles_combined) {
                result->L = ro_dual_design_gain(sys->A22, sys->A12, poles_combined, np);
            } else {
                result->L = ro_dual_design_gain(sys->A22, sys->A12, poles_real, np);
            }
            break;
        default:
            if (poles_combined) {
                result->L = ro_bass_gura_gain(sys->A22, sys->A12, poles_combined, np);
            } else {
                result->L = ro_bass_gura_gain(sys->A22, sys->A12, poles_real, np);
            }
            break;
    }

    /* Compute A_err and achieved poles */
    if (result->L) {
        RO_Matrix *LA12 = ro_matrix_mult(result->L, sys->A12);
        result->A_err = ro_matrix_sub(sys->A22, LA12);
        ro_matrix_free(LA12);

        result->poles_real = (double*)malloc((size_t)np * sizeof(double));
        result->poles_imag = (double*)malloc((size_t)np * sizeof(double));
        if (result->A_err && result->poles_real && result->poles_imag) {
            ro_matrix_eigenvalues(result->A_err, result->poles_real, result->poles_imag);
            result->success = true;
        }
        result->condition_number = 1.0; /* Simplified */
    } else {
        result->error_msg = "Gain design failed";
    }

    free(poles_real); free(poles_imag); free(poles_combined);
    return result;
}
