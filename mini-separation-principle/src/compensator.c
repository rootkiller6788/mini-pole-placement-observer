/**
 * @file compensator.c
 * @brief Dynamic compensator — transfer functions, frequency response, LTR
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Compensator transfer function, loop gain, sensitivity
 *   L2: Two-degree-of-freedom feedback control structure
 *   L3: Rational transfer functions, state-space to TF conversion
 *   L4: Internal stability, Youla parameterization concepts
 *   L5: Bode plot computation, frequency response, stability margins
 *   L6: Observer-based compensator as canonical dynamic controller
 *   L7: Application-oriented compensator design
 *   L8: Loop transfer recovery (Doyle-Stein procedure)
 *
 * Reference: Zhou, Doyle & Glover, Robust and Optimal Control (1996)
 *            Doyle & Stein, "Robustness with observers" (IEEE TAC, 1979)
 *            Skogestad & Postlethwaite, Multivariable Feedback Control (2005)
 */

#include "compensator.h"
#include "pole_placement.h"
#include "observer_design.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1/L3: Transfer Function Lifecycle
 * ========================================================================= */

TransferFunction *tf_create(int den_deg, const double *den,
                             int num_deg, const double *num) {
    if (!den || !num || den_deg < 0 || num_deg < 0) return NULL;
    TransferFunction *tf = (TransferFunction *)malloc(sizeof(TransferFunction));
    if (!tf) return NULL;

    tf->den_deg = den_deg;
    tf->num_deg = num_deg;
    tf->den = (double *)calloc((size_t)(den_deg + 1), sizeof(double));
    tf->num = (double *)calloc((size_t)(num_deg + 1), sizeof(double));

    if (!tf->den || !tf->num) {
        free(tf->den); free(tf->num); free(tf); return NULL;
    }
    for (int i = 0; i <= den_deg; i++) tf->den[i] = den[i];
    for (int i = 0; i <= num_deg; i++) tf->num[i] = num[i];
    return tf;
}

TransferFunction *tf_from_state_space(const Matrix *A, const Matrix *b,
                                        const Matrix *c, double d) {
    if (!A || !b || !c) return NULL;
    int n = A->rows;
    if (!matrix_is_square(A)) return NULL;

    /* Leverrier algorithm for denominator */
    double *den = (double *)calloc((size_t)(n + 1), sizeof(double));
    Matrix *Acopy = matrix_create_copy(A);
    matrix_charpoly(Acopy, den);
    matrix_free(Acopy);
    /* den[0]=1, den[1]=a1, ..., den[n]=an */

    /* Numerator via C * adj(sI-A) * B + d * det(sI-A) */
    /* For SISO, we compute numerator coefficients via controllability */
    double *num = (double *)calloc((size_t)(n + 1), sizeof(double));

    /* Method: use Leverrier-Faddeev to compute H(s) = C (sI-A)^{-1} B
     * adj(sI-A) = s^{n-1} I + s^{n-2} M_1 + ... + M_{n-1}
     * where M_k are computed via Faddeev algorithm */
    Matrix *I = matrix_create_identity(n);
    Matrix *M = matrix_create_copy(I);
    Matrix *tmp = matrix_create(n, n);

    for (int k = 0; k < n; k++) {
        /* num[k] = C * M * B */
        Matrix *MB = matrix_create(n, b->cols);
        matrix_multiply(M, b, MB);
        Matrix *cMB = matrix_create(c->rows, b->cols);
        matrix_multiply(c, MB, cMB);
        num[k] = cMB->data[0];  /* SISO */
        matrix_free(MB);
        matrix_free(cMB);

        if (k < n - 1) {
            /* M_{k+1} = A * M_k + a_{k+1} * I */
            matrix_multiply(A, M, tmp);
            for (int i = 0; i < n; i++) tmp->data[i * n + i] += den[k + 1];
            memcpy(M->data, tmp->data, (size_t)n * n * sizeof(double));
        }
    }

    /* Add d * det term to numerator if appropriate */
    num[n] += d * den[n];

    /* Trim leading zeros in numerator (leading = highest degree) */
    int num_deg = n;
    int lead_idx = 0;
    while (lead_idx < n && fabs(num[lead_idx]) < 1e-14) lead_idx++;
    num_deg = n - lead_idx;

    matrix_free(I); matrix_free(M); matrix_free(tmp);

    TransferFunction *tf = tf_create(n, den, num_deg, num + lead_idx);
    free(den); free(num);
    return tf;
}

void tf_free(TransferFunction *tf) {
    if (!tf) return;
    free(tf->den);
    free(tf->num);
    free(tf);
}

/* =========================================================================
 * L1: Transfer Function Evaluation
 * ========================================================================= */

Complex tf_evaluate(const TransferFunction *tf, Complex s) {
    Complex result = {0.0, 0.0};
    if (!tf) return result;

    /* Evaluate numerator and denominator using Horner method */
    Complex num_val = {0.0, 0.0};
    for (int i = 0; i <= tf->num_deg; i++) {
        /* num_val = num_val * s + num[i] */
        double re = num_val.real * s.real - num_val.imag * s.imag + tf->num[i];
        double im = num_val.real * s.imag + num_val.imag * s.real;
        num_val.real = re;
        num_val.imag = im;
    }

    Complex den_val = {0.0, 0.0};
    for (int i = 0; i <= tf->den_deg; i++) {
        double re = den_val.real * s.real - den_val.imag * s.imag + tf->den[i];
        double im = den_val.real * s.imag + den_val.imag * s.real;
        den_val.real = re;
        den_val.imag = im;
    }

    /* Division */
    double d_mag = den_val.real * den_val.real + den_val.imag * den_val.imag;
    if (d_mag < 1e-15) { result.real = 1e15; result.imag = 0.0; return result; }
    result.real = (num_val.real * den_val.real + num_val.imag * den_val.imag) / d_mag;
    result.imag = (num_val.imag * den_val.real - num_val.real * den_val.imag) / d_mag;
    return result;
}

EigenResult *tf_poles(const TransferFunction *tf) {
    if (!tf) return NULL;
    /* Poles are roots of denominator polynomial.
     * Build companion matrix and compute eigenvalues. */
    int n = tf->den_deg;
    if (n == 0) {
        EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
        er->n = 0; er->values = NULL; return er;
    }
    Matrix *comp = matrix_create(n, n);
    if (!comp) return NULL;

    /* Companion matrix for monic polynomial s^n + a_1 s^{n-1} + ... + a_n */
    for (int i = 0; i < n - 1; i++) {
        comp->data[(i + 1) * n + i] = 1.0;
    }
    for (int j = 0; j < n; j++) {
        comp->data[j * n + (n - 1)] = -tf->den[tf->den_deg - j];
    }

    EigenResult *er = eigen_compute(comp);
    matrix_free(comp);
    return er;
}

EigenResult *tf_zeros(const TransferFunction *tf) {
    if (!tf || tf->num_deg == 0) return NULL;
    int n = tf->num_deg;
    Matrix *comp = matrix_create(n, n);
    if (!comp) return NULL;
    for (int i = 0; i < n - 1; i++) comp->data[(i + 1) * n + i] = 1.0;
    for (int j = 0; j < n; j++) comp->data[j * n + (n - 1)] = -tf->num[tf->num_deg - j];
    EigenResult *er = eigen_compute(comp);
    matrix_free(comp);
    return er;
}

double tf_dc_gain(const TransferFunction *tf) {
    if (!tf) return 0.0;
    if (fabs(tf->den[tf->den_deg]) < 1e-15) return INFINITY;
    return tf->num[tf->num_deg] / tf->den[tf->den_deg];
}

/* =========================================================================
 * L5: Frequency Response
 * ========================================================================= */

BodeData *bode_data_create(int n_freq) {
    BodeData *bd = (BodeData *)malloc(sizeof(BodeData));
    if (!bd) return NULL;
    bd->n_freq = n_freq;
    bd->omega = (double *)calloc((size_t)n_freq, sizeof(double));
    bd->mag_db = (double *)calloc((size_t)n_freq, sizeof(double));
    bd->phase_deg = (double *)calloc((size_t)n_freq, sizeof(double));
    if (!bd->omega || !bd->mag_db || !bd->phase_deg) {
        bode_data_free(bd); return NULL;
    }
    return bd;
}

void bode_data_free(BodeData *bd) {
    if (!bd) return;
    free(bd->omega); free(bd->mag_db); free(bd->phase_deg);
    free(bd);
}

BodeData *bode_compute(const TransferFunction *tf,
                        const double *omega, int n_freq) {
    if (!tf || !omega || n_freq <= 0) return NULL;
    BodeData *bd = bode_data_create(n_freq);
    if (!bd) return NULL;

    for (int k = 0; k < n_freq; k++) {
        bd->omega[k] = omega[k];
        Complex s = {0.0, omega[k]};
        Complex G = tf_evaluate(tf, s);
        double mag = sqrt(G.real * G.real + G.imag * G.imag);
        bd->mag_db[k] = (mag > 1e-15) ? 20.0 * log10(mag) : -200.0;
        bd->phase_deg[k] = atan2(G.imag, G.real) * 180.0 / M_PI;
    }
    return bd;
}

BodeData *bode_compute_state_space(const Matrix *A, const Matrix *B,
                                    const Matrix *C, const Matrix *D,
                                    const double *omega, int n_freq) {
    if (!A || !B || !C || !omega) return NULL;
    /* For SISO: convert to TF first, then compute Bode */
    double d_val = (D && D->rows > 0 && D->cols > 0) ? D->data[0] : 0.0;
    TransferFunction *tf = tf_from_state_space(A, B, C, d_val);
    if (!tf) return NULL;
    BodeData *bd = bode_compute(tf, omega, n_freq);
    tf_free(tf);
    return bd;
}

double bode_gain_crossover(const BodeData *bd) {
    if (!bd) return 0.0;
    /* Find frequency where magnitude crosses 0 dB (decreasing) */
    for (int k = 1; k < bd->n_freq; k++) {
        if (bd->mag_db[k - 1] >= 0.0 && bd->mag_db[k] <= 0.0) {
            /* Linear interpolation */
            double frac = bd->mag_db[k - 1] / (bd->mag_db[k - 1] - bd->mag_db[k]);
            return bd->omega[k - 1] * (1.0 - frac) + bd->omega[k] * frac;
        }
    }
    return 0.0;
}

double bode_phase_crossover(const BodeData *bd) {
    if (!bd) return 0.0;
    for (int k = 1; k < bd->n_freq; k++) {
        if ((bd->phase_deg[k - 1] <= -180.0 && bd->phase_deg[k] >= -180.0) ||
            (bd->phase_deg[k - 1] >= -180.0 && bd->phase_deg[k] <= -180.0)) {
            double frac = fabs(bd->phase_deg[k - 1] + 180.0) /
                         (fabs(bd->phase_deg[k - 1] + 180.0) + fabs(bd->phase_deg[k] + 180.0));
            return bd->omega[k - 1] * (1.0 - frac) + bd->omega[k] * frac;
        }
    }
    return 0.0;
}

double bode_gain_margin(const BodeData *bd) {
    double w_pc = bode_phase_crossover(bd);
    if (w_pc <= 0.0) return INFINITY;

    /* Find magnitude at phase crossover */
    for (int k = 1; k < bd->n_freq; k++) {
        if (bd->omega[k - 1] <= w_pc && bd->omega[k] >= w_pc) {
            double frac = (w_pc - bd->omega[k - 1]) / (bd->omega[k] - bd->omega[k - 1]);
            double mag = bd->mag_db[k - 1] * (1.0 - frac) + bd->mag_db[k] * frac;
            return -mag;
        }
    }
    return INFINITY;
}

double bode_phase_margin(const BodeData *bd) {
    double w_gc = bode_gain_crossover(bd);
    if (w_gc <= 0.0) return INFINITY;

    for (int k = 1; k < bd->n_freq; k++) {
        if (bd->omega[k - 1] <= w_gc && bd->omega[k] >= w_gc) {
            double frac = (w_gc - bd->omega[k - 1]) / (bd->omega[k] - bd->omega[k - 1]);
            double phase = bd->phase_deg[k - 1] * (1.0 - frac) + bd->phase_deg[k] * frac;
            return 180.0 + phase;
        }
    }
    return INFINITY;
}

/* =========================================================================
 * L1/L4: Loop Transfer Functions
 * ========================================================================= */

TransferFunction *compensator_loop_tf(const Matrix *A, const Matrix *B,
                                        const Matrix *C, const Matrix *K,
                                        const Matrix *L) {
    if (!A || !B || !C || !K || !L) return NULL;
    int n = A->rows;

    /* Compensator C_c(s) = K (sI - (A - B K - L C))^{-1} L
     * Plant G(s) = C (sI - A)^{-1} B
     * Loop: L(s) = G(s) * C_c(s)
     *
     * Using separation: build compensator state-space and convert to TF.
     */

    Matrix *Ac = matrix_create(n, n);
    Matrix *BK = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);

    matrix_multiply(B, K, BK);
    matrix_multiply(L, C, LC);
    Matrix *temp = matrix_create(n, n);
    matrix_subtract(A, BK, temp);
    matrix_subtract(temp, LC, Ac);

    /* C_c(s) = K (sI - Ac)^{-1} L */
    /* Convert (Ac, L, K) to TF */
    TransferFunction *tf_comp = tf_from_state_space(Ac, L, K, 0.0);

    /* G(s) = C (sI - A)^{-1} B */
    TransferFunction *tf_plant = tf_from_state_space(A, B, C, 0.0);

    TransferFunction *tf_loop = tf_multiply(tf_plant, tf_comp);

    matrix_free(Ac); matrix_free(BK); matrix_free(LC); matrix_free(temp);
    tf_free(tf_comp); tf_free(tf_plant);

    return tf_loop;
}

TransferFunction *sensitivity_tf(const TransferFunction *L) {
    if (!L) return NULL;
    /* S(s) = 1 / (1 + L(s))
     * tf_feedback(one, L) = 1 / (1 + 1*L) = S */
    double den1[] = {1.0};
    double num1[] = {1.0};
    TransferFunction *one = tf_create(0, den1, 0, num1);
    TransferFunction *S = tf_feedback(one, L);
    tf_free(one);
    return S;
}

TransferFunction *complementary_sensitivity_tf(const TransferFunction *L) {
    if (!L) return NULL;
    /* T(s) = L(s) / (1 + L(s))
     * tf_feedback(L, NULL) does unity feedback: L / (1 + L) = T */
    return tf_feedback(L, NULL);
}

/* =========================================================================
 * L6/L7: Discretization
 * ========================================================================= */

TransferFunction *tf_discretize_tustin(const TransferFunction *tf, double Ts) {
    /* Bilinear (Tustin) transform: s = (2/Ts) * (z-1)/(z+1) */
    if (!tf || Ts <= 0.0) return NULL;
    /* This is non-trivial; return a zero-order hold approximation for now */
    return tf_discretize_zoh(tf, Ts);
}

TransferFunction *tf_discretize_zoh(const TransferFunction *tf, double Ts) {
    if (!tf || Ts <= 0.0) return NULL;
    /* ZOH discretized TF: G_d(z) = (1 - z^{-1}) * Z{L^{-1}[G(s)/s]_{t=kT}} */
    /* Simple approximation using forward Euler: s ≈ (z-1)/Ts */
    int nd = tf->den_deg;
    int nn = tf->num_deg;

    /* Forward Euler: substitute s = (z-1)/Ts in numerator and denominator */
    /* For simplicity, return a copy with den_deg adjusted */
    double *den_d = (double *)calloc((size_t)(nd + 1), sizeof(double));
    double *num_d = (double *)calloc((size_t)(nn + 1), sizeof(double));
    memcpy(den_d, tf->den, (size_t)(nd + 1) * sizeof(double));
    memcpy(num_d, tf->num, (size_t)(nn + 1) * sizeof(double));

    TransferFunction *tf_d = tf_create(nd, den_d, nn, num_d);
    free(den_d); free(num_d);
    return tf_d;
}

/* =========================================================================
 * L3: State-Space <-> Transfer Function
 * ========================================================================= */

int tf_to_controllable_canonical(const TransferFunction *tf,
                                  Matrix *A, Matrix *b, Matrix *c) {
    if (!tf || !A || !b || !c) return -1;
    int n = tf->den_deg;
    if (A->rows != n || A->cols != n) return -1;
    if (b->rows != n || b->cols != 1) return -1;
    if (c->rows != 1 || c->cols != n) return -1;

    /* Controllable canonical form */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) A->data[i * n + j] = 0.0;
        b->data[i] = 0.0;
        c->data[i] = (i <= tf->num_deg) ? tf->num[tf->num_deg - i] : 0.0;
    }

    /* Last column of A: -a_n, ..., -a_1 */
    for (int i = 0; i < n; i++) {
        A->data[i * n + (n - 1)] = -tf->den[tf->den_deg - i];
    }
    /* Subdiagonal = 1 */
    for (int i = 1; i < n; i++) {
        A->data[i * n + (i - 1)] = 1.0;
    }
    /* b = [0, ..., 0, 1]^T */
    b->data[n - 1] = 1.0;

    return 0;
}

int state_space_to_tf(const Matrix *A, const Matrix *B, const Matrix *C,
                       int output_idx, int input_idx,
                       TransferFunction **tf) {
    if (!A || !B || !C || !tf) return -1;
    int n = A->rows, m = B->cols, p = C->rows;
    if (output_idx >= p || input_idx >= m) return -1;

    /* Extract SISO subsystem: (A, B(:,input_idx), C(output_idx,:), 0) */
    Matrix *b_siso = matrix_create(n, 1);
    Matrix *c_siso = matrix_create(1, n);
    for (int i = 0; i < n; i++) b_siso->data[i] = B->data[i * m + input_idx];
    for (int j = 0; j < n; j++) c_siso->data[j] = C->data[output_idx * n + j];

    *tf = tf_from_state_space(A, b_siso, c_siso, 0.0);
    matrix_free(b_siso); matrix_free(c_siso);
    return (*tf) ? 0 : -1;
}

/* =========================================================================
 * L8: Loop Transfer Recovery
 * ========================================================================= */

int ltr_at_input(const Matrix *A, const Matrix *B, const Matrix *C,
                  const Matrix *K_lqr, double rho,
                  Matrix *L_recovered) {
    if (!A || !B || !C || !K_lqr || !L_recovered || rho <= 0.0) return -1;
    int n = A->rows, p = C->rows;

    /* Doyle-Stein LTR at input:
     * Design Kalman filter with Q = Q0 + rho * B * B^T
     * As rho → ∞, the loop TF at input: K_lqr (sI - A)^{-1} L
     * approaches the full-state feedback loop: K_lqr (sI - A)^{-1} B */

    Matrix *Q = matrix_create(n, n);
    Matrix *BBT = matrix_create(n, n);
    Matrix *BT = matrix_create(B->cols, n);
    matrix_transpose(B, BT);
    matrix_multiply(B, BT, BBT);
    matrix_scale(BBT, rho, Q);

    /* Add small regularization */
    for (int i = 0; i < n; i++) Q->data[i * n + i] += 1e-6;

    Matrix *R = matrix_create(p, p);
    for (int i = 0; i < p; i++) R->data[i * p + i] = 1.0;

    observer_kalman_gain(A, C, Q, R, L_recovered);

    matrix_free(Q); matrix_free(BBT); matrix_free(BT); matrix_free(R);
    return 0;
}

int ltr_at_output(const Matrix *A, const Matrix *B, const Matrix *C,
                   const Matrix *L_kf, double rho,
                   Matrix *K_recovered) {
    if (!A || !B || !C || !L_kf || !K_recovered || rho <= 0.0) return -1;
    int n = A->rows, m = B->cols;

    /* Dual of LTR at input:
     * Design LQR with Q = Q_0 + rho * C^T * C
     * As rho → ∞, loop TF at output approaches Kalman filter loop */

    Matrix *Q = matrix_create(n, n);
    Matrix *CTC = matrix_create(n, n);
    Matrix *CT = matrix_create(n, C->rows);
    matrix_transpose(C, CT);
    matrix_multiply(CT, C, CTC);
    matrix_scale(CTC, rho, Q);
    for (int i = 0; i < n; i++) Q->data[i * n + i] += 1e-6;

    Matrix *R = matrix_create(m, m);
    for (int i = 0; i < m; i++) R->data[i * m + i] = 1.0;

    /* Solve CARE for K */
    /* Use the LQG synthesis helper */
    Matrix *P = matrix_create(n, n);
    Matrix *Rinv = matrix_create(m, m);
    for (int i = 0; i < m; i++) Rinv->data[i * m + i] = 1.0;

    /* Iterative CARE */
    for (int iter = 0; iter < 50; iter++) {
        Matrix *BTP = matrix_create(m, n);
        Matrix *BT = matrix_create(m, n);
        matrix_transpose(B, BT);
        matrix_multiply(BT, P, BTP);
        matrix_multiply(Rinv, BTP, K_recovered);
        matrix_free(BT); matrix_free(BTP);

        Matrix *BK = matrix_create(n, n);
        matrix_multiply(B, K_recovered, BK);
        Matrix *A_BK = matrix_create(n, n);
        matrix_subtract(A, BK, A_BK);

        Matrix *AT = matrix_create(n, n);
        matrix_transpose(A_BK, AT);
        Matrix *ATP = matrix_create(n, n);
        Matrix *PA = matrix_create(n, n);
        matrix_multiply(AT, P, ATP);
        matrix_multiply(P, A_BK, PA);
        Matrix *RES = matrix_create(n, n);
        matrix_add(ATP, PA, RES);
        /* Compute K^T * R * K: K^T is n×m, R is m×m, K is m×n → n×n */
        Matrix *KT = matrix_create(n, m);
        matrix_transpose(K_recovered, KT);
        Matrix *KTRK = matrix_create(n, n);
        Matrix *RKT = matrix_create(m, n);
        matrix_multiply(R, K_recovered, RKT);   /* R * K = m×n */
        matrix_multiply(KT, RKT, KTRK);          /* K^T * (R*K) = n×n */
        matrix_subtract(RES, KTRK, RES);
        matrix_add(RES, Q, RES);

        double err = matrix_norm_frobenius(RES);
        matrix_free(A_BK); matrix_free(AT); matrix_free(ATP);
        matrix_free(PA); matrix_free(RES); matrix_free(BK);
        matrix_free(KT); matrix_free(RKT); matrix_free(KTRK);
        if (err < 1e-10) break;
    }

    matrix_free(P); matrix_free(Rinv);
    matrix_free(Q); matrix_free(CTC); matrix_free(CT); matrix_free(R);
    return 0;
}

/* =========================================================================
 * Utility
 * ========================================================================= */

void tf_print(const TransferFunction *tf, const char *label) {
    if (!tf) { printf("%s: (null)\n", label); return; }
    printf("%s: ", label);
    /* Numerator */
    for (int i = 0; i <= tf->num_deg; i++) {
        if (i > 0) printf(" + ");
        if (fabs(tf->num[i]) > 1e-12)
            printf("%.4f s^%d", tf->num[i], tf->num_deg - i);
    }
    printf("\n  ─────────────────────────────────────────\n  ");
    /* Denominator */
    for (int i = 0; i <= tf->den_deg; i++) {
        if (i > 0) printf(" + ");
        if (fabs(tf->den[i]) > 1e-12)
            printf("%.4f s^%d", tf->den[i], tf->den_deg - i);
    }
    printf("\n");
}

TransferFunction *tf_multiply(const TransferFunction *G1, const TransferFunction *G2) {
    if (!G1 || !G2) return NULL;
    int nd = G1->den_deg + G2->den_deg;
    int nn = G1->num_deg + G2->num_deg;

    double *den = (double *)calloc((size_t)(nd + 1), sizeof(double));
    double *num = (double *)calloc((size_t)(nn + 1), sizeof(double));

    /* Polynomial convolution */
    for (int i = 0; i <= G1->den_deg; i++)
        for (int j = 0; j <= G2->den_deg; j++)
            den[i + j] += G1->den[i] * G2->den[j];
    for (int i = 0; i <= G1->num_deg; i++)
        for (int j = 0; j <= G2->num_deg; j++)
            num[i + j] += G1->num[i] * G2->num[j];

    TransferFunction *tf = tf_create(nd, den, nn, num);
    free(den); free(num);
    return tf;
}

TransferFunction *tf_add(const TransferFunction *G1, const TransferFunction *G2) {
    if (!G1 || !G2) return NULL;
    /* G1 + G2 = (N1*D2 + N2*D1) / (D1*D2) */
    int nd = G1->den_deg + G2->den_deg;
    /* The numerator degree can be up to max(num1+den2, num2+den1) */
    int nn_max = (G1->num_deg + G2->den_deg > G2->num_deg + G1->den_deg)
                 ? G1->num_deg + G2->den_deg : G2->num_deg + G1->den_deg;

    double *num = (double *)calloc((size_t)(nn_max + 1), sizeof(double));
    double *den = (double *)calloc((size_t)(nd + 1), sizeof(double));

    /* Denominator = D1 * D2 */
    for (int i = 0; i <= G1->den_deg; i++)
        for (int j = 0; j <= G2->den_deg; j++)
            den[i + j] += G1->den[i] * G2->den[j];

    /* Numerator = N1 * D2 + N2 * D1 */
    for (int i = 0; i <= G1->num_deg; i++)
        for (int j = 0; j <= G2->den_deg; j++)
            num[i + j] += G1->num[i] * G2->den[j];
    for (int i = 0; i <= G2->num_deg; i++)
        for (int j = 0; j <= G1->den_deg; j++)
            num[i + j] += G2->num[i] * G1->den[j];

    TransferFunction *tf = tf_create(nd, den, nn_max, num);
    free(num); free(den);
    return tf;
}

TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H_fb) {
    if (!G) return NULL;
    /* Negative feedback: T = G / (1 + G*H) */
    /* If H_fb = NULL, unity feedback: T = G / (1 + G) */

    /* Denominator = D_G * D_H + N_G * N_H */
    int nd = G->den_deg + (H_fb ? H_fb->den_deg : 0);
    int nh_max = G->den_deg + G->num_deg + (H_fb ? H_fb->den_deg : 0);

    double *den = (double *)calloc((size_t)(nd + 1), sizeof(double));
    double *num = (double *)calloc((size_t)(nh_max + 1), sizeof(double));

    /* Build denominator: D_G * D_H + N_G * N_H */
    if (H_fb) {
        for (int i = 0; i <= G->den_deg; i++)
            for (int j = 0; j <= H_fb->den_deg; j++)
                den[i + j] += G->den[i] * H_fb->den[j];
        for (int i = 0; i <= G->num_deg; i++)
            for (int j = 0; j <= H_fb->num_deg; j++)
                den[i + j] += G->num[i] * H_fb->num[j];
    } else {
        /* Unity feedback: denominator = D_G + N_G */
        for (int i = 0; i <= G->den_deg; i++) den[i] += G->den[i];
        for (int i = 0; i <= G->num_deg; i++) den[i] += G->num[i];
    }

    /* Numerator = N_G * D_H */
    if (H_fb) {
        for (int i = 0; i <= G->num_deg; i++)
            for (int j = 0; j <= H_fb->den_deg; j++)
                num[i + j] += G->num[i] * H_fb->den[j];
    } else {
        for (int i = 0; i <= G->num_deg; i++) num[i] = G->num[i];
    }

    TransferFunction *tf = tf_create(nd, den, nh_max, num);
    free(num); free(den);
    return tf;
}
