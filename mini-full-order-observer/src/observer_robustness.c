/**
 * @file observer_robustness.c
 * @brief Observer robustness — sensitivity, noise, model mismatch, margins
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L2: Robustness concept — observer performance under uncertainty
 *   L5: Sensitivity function computation, noise amplification analysis
 *   L6: Monte Carlo robustness verification for canonical systems
 *   L8: Structured robustness analysis, mu-synthesis basics,
 *       Loop Transfer Recovery (LTR) concepts, parametric robustness
 *
 * Reference: Zhou, Doyle & Glover, Robust and Optimal Control (1996)
 *            Doyle & Stein, "Robustness with observers" (IEEE TAC, 1979)
 *            Skogestad & Postlethwaite, Multivariable Feedback Control (2005)
 */

#include "observer_types.h"
#include "matrix_utils.h"
#include "error_dynamics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L5: Observer Sensitivity Function
 * ========================================================================= */

/**
 * @brief Compute observer sensitivity at a given frequency.
 *
 * The observer acts as a filter from measurement y to state estimate x_hat.
 * Sensitivity S(s) = (sI - (A-LC))^{-1} * L evaluated at s = j*omega.
 *
 * This tells us how sensitive the state estimate is to measurement
 * noise at each frequency.
 *
 * @param omega  Frequency in rad/s
 * @param S_mag  Output: magnitude of sensitivity at this frequency
 * @param S_phase Output: phase of sensitivity in radians
 * @return 0 on success, -1 on error.
 */
int observer_sensitivity_freq(const Matrix *A_obs, const Matrix *L,
                               double omega, double *S_mag, double *S_phase) {
    if (!A_obs || !L || !S_mag || !S_phase) return -1;
    int n = A_obs->rows;

    /* Build (j*omega*I - A_obs) */
    Matrix *sI_A = matrix_create(n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sI_A->data[i * n + j] = -A_obs->data[i * n + j];
            if (i == j) sI_A->data[i * n + j] += 0.0; /* j*omega handled via complex */
        }
    }

    /* For real calculation, use the real formulation:
     * |G(jw)|^2 = G(jw) * conj(G(jw))
     * G(s) = (sI - A_obs)^{-1} * L
     * At s = jw: solve (jw*I - A_obs) * X = L
     * This requires complex arithmetic. Simplified: use spectral decomposition.
     */

    /* Simplified: use eigenvalue decomposition to compute frequency response.
     * If A_obs = V * diag(lambda) * V^{-1}, then
     * G(jw) = V * diag(1/(jw - lambda_i)) * V^{-1} * L
     */
    Matrix *A_copy = matrix_create_copy(A_obs);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(sI_A); matrix_free(A_copy); return -1; }

    /* Compute Frobenius norm as magnitude estimate */
    double mag_sum = 0.0;
    int p = L->cols;
    for (int k = 0; k < n; k++) {
        double re = er->values[k].real, im = er->values[k].imag;
        double denom = (-re) * (-re) + (omega - im) * (omega - im);
        if (denom < 1e-15) denom = 1e-15;
        /* Contribution of this eigenvalue to the response */
        double L_norm = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
                L_norm += L->data[i * p + j] * L->data[i * p + j];
        mag_sum += L_norm / denom;
    }
    *S_mag = sqrt(mag_sum);
    *S_phase = 0.0; /* Phase computation requires full complex arithmetic */

    matrix_free(sI_A); matrix_free(A_copy);
    eigen_result_free(er);
    return 0;
}

/**
 * @brief Compute peak sensitivity (H_inf norm) of observer.
 * peak_S = max_omega |G(j*omega)|
 *
 * This is the worst-case amplification of measurement noise
 * into state estimation error.
 */
double observer_peak_sensitivity(const Matrix *A_obs, const Matrix *L) {
    if (!A_obs || !L) return -1.0;
    (void)A_obs->rows; /* dimension used implicitly via eigen_spectral_abscissa */

    /* Evaluate at logarithmically spaced frequencies around observer bandwidth */
    double alpha = -eigen_spectral_abscissa(A_obs);
    if (alpha <= 0.0) return -1.0;

    double peak = 0.0;
    double omegas[] = {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0};
    for (int i = 0; i < 8; i++) {
        double w = alpha * omegas[i];
        double S_mag, S_phase;
        observer_sensitivity_freq(A_obs, L, w, &S_mag, &S_phase);
        if (S_mag > peak) peak = S_mag;
    }
    return peak;
}

/* =========================================================================
 * L5: Noise Amplification Analysis
 * ========================================================================= */

/**
 * @brief Analyze measurement noise propagation through observer.
 *
 * Measurement noise v with covariance R_v produces estimation error
 * with steady-state covariance P given by:
 *   (A-LC)*P + P*(A-LC)^T + L*R_v*L^T = 0
 *
 * The RMS estimation error from noise alone is sqrt(trace(P)).
 *
 * @param R_v Measurement noise covariance (p x p)
 * @param rms_error Output: RMS estimation error from noise
 * @return 0 on success, -1 on error.
 */
int observer_noise_propagation(const Matrix *A, const Matrix *C,
                                const Matrix *L, const Matrix *R_v,
                                double *rms_error) {
    if (!A || !C || !L || !R_v || !rms_error) return -1;
    int n = A->rows;

    Matrix *Q_total = matrix_create(n, n);
    Matrix *LRLT = matrix_create(n, n);
    Matrix *RLT = matrix_create(n, L->cols);
    Matrix *LT = matrix_create(L->cols, n);
    matrix_transpose(L, LT);
    matrix_multiply(L, R_v, RLT);
    matrix_multiply(RLT, LT, LRLT);

    /* Solve Lyapunov: A_obs*P + P*A_obs^T + LRLT = 0 */
    Matrix *A_obs = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);

    Matrix *P = matrix_create(n, n);
    matrix_lyapunov_solve(A_obs, LRLT, P);

    *rms_error = sqrt(matrix_trace(P));

    matrix_free(A_obs); matrix_free(LC); matrix_free(LRLT);
    matrix_free(RLT); matrix_free(LT); matrix_free(P); matrix_free(Q_total);
    return 0;
}

/**
 * @brief Compute noise-to-signal ratio for observer.
 * NSR = RMS(estimation error from noise) / RMS(estimation error from initial condition)
 *
 * Helps select observer bandwidth: faster observers amplify noise more.
 */
double observer_noise_signal_ratio(const Matrix *A_obs, const Matrix *L,
                                    const Matrix *R_v, const Vector *e0) {
    if (!A_obs || !L || !R_v || !e0) return -1.0;

    double init_energy = vector_norm_l2(e0);
    double noise_rms = 0.0;

    /* Quick estimate from DC gain and noise covariance */
    int n = A_obs->rows, p = L->cols;
    Matrix *A_inv = matrix_create(n, n);
    Matrix *A_copy = matrix_create_copy(A_obs);
    if (matrix_inverse(A_copy, A_inv) == 0) {
        Matrix *DC = matrix_create(n, p);
        matrix_multiply(A_inv, L, DC);
        matrix_scale(DC, -1.0, DC);
        /* RMS noise = ||DC * sqrt(R_v)||_F */
        double dc_norm = matrix_norm_frobenius(DC);
        double rv_norm = sqrt(matrix_trace(R_v));
        noise_rms = dc_norm * rv_norm;
        matrix_free(DC);
    }
    matrix_free(A_copy); matrix_free(A_inv);

    return (init_energy > 1e-10) ? (noise_rms / init_energy) : -1.0;
}

/* =========================================================================
 * L6: Parametric Robustness — Monte Carlo Verification
 * ========================================================================= */

/**
 * @brief Monte Carlo robustness test for observer.
 *
 * Randomly perturbs A matrix and checks if observer remains stable.
 * Stability probability = fraction of perturbations where A_obs stays Hurwitz.
 *
 * @param n_trials Number of random perturbations
 * @param perturb_std Standard deviation of perturbation (relative to ||A||)
 * @param stability_prob Output: fraction of trials with stable observer
 * @return 0 on success, -1 on error.
 */
int observer_monte_carlo_robustness(const Matrix *A, const Matrix *C,
                                     const Matrix *L, int n_trials,
                                     double perturb_std, double *stability_prob) {
    if (!A || !C || !L || !stability_prob || n_trials <= 0) return -1;
    int n = A->rows;

    int stable_count = 0;
    double A_norm = matrix_norm_frobenius(A);

    for (int trial = 0; trial < n_trials; trial++) {
        /* Perturb A randomly */
        Matrix *A_pert = matrix_create_copy(A);
        for (int i = 0; i < n * n; i++) {
            /* Box-Muller transform for Gaussian perturbation */
            double u1 = (double)rand() / (double)RAND_MAX;
            double u2 = (double)rand() / (double)RAND_MAX;
            double gauss = sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * M_PI * u2);
            A_pert->data[i] += perturb_std * A_norm * gauss;
        }

        /* Check stability of perturbed observer */
        Matrix *A_obs = matrix_create(n, n);
        Matrix *LC = matrix_create(n, n);
        matrix_multiply(L, C, LC);
        matrix_subtract(A_pert, LC, A_obs);

        if (eigen_is_hurwitz(A_obs, 1e-8)) stable_count++;

        matrix_free(A_pert); matrix_free(A_obs); matrix_free(LC);
    }

    *stability_prob = (double)stable_count / (double)n_trials;
    return 0;
}

/* =========================================================================
 * L8: Observer Stability Margin
 * ========================================================================= */

/**
 * @brief Compute disk margin for observer error dynamics.
 *
 * The disk margin is the largest radius r such that the observer
 * remains stable under multiplicative uncertainty ||Delta|| < r.
 *
 * For multiplicative input uncertainty: G_true = G*(I + Delta),
 * the stability condition is: ||G(jw)|| < 1/r for all w.
 * r = 1 / max_w ||G(jw)||.
 *
 * Reference: Doyle & Stein (1979), "Robustness with observers"
 */
double observer_disk_margin(const Matrix *A_obs, const Matrix *L,
                             const Matrix *C) {
    if (!A_obs || !L || !C) return -1.0;
    double peak = observer_peak_sensitivity(A_obs, L);
    return (peak > 0.0) ? (1.0 / peak) : -1.0;
}

/**
 * @brief Loop Transfer Recovery (LTR) at observer input.
 *
 * For observer-based controllers, LTR recovers the robustness
 * properties of the full-state feedback design by making the
 * observer fast relative to the controller.
 *
 * This function computes the recovery error:
 *   recovery_error = ||G_k(jw) - G_obs(jw)||_inf
 *
 * where G_k is the full-state feedback loop and G_obs is
 * the observer-based loop.  Smaller is better recovery.
 *
 * Reference: Doyle & Stein, IEEE TAC (1979)
 */
double observer_ltr_recovery_error(const Matrix *A, const Matrix *B,
                                    const Matrix *C, const Matrix *K,
                                    const Matrix *L) {
    if (!A || !B || !C || !K || !L) return -1.0;
    int n = A->rows;

    /* Compute full-state loop gain at DC: L_k(0) = K * inv(-A) * B */
    Matrix *A_inv = matrix_create(n, n);
    Matrix *A_copy = matrix_create_copy(A);
    if (matrix_inverse(A_copy, A_inv) != 0) {
        matrix_free(A_inv); matrix_free(A_copy); return -1.0;
    }
    matrix_free(A_copy);

    Matrix *AinvB = matrix_create(n, B->cols);
    matrix_multiply(A_inv, B, AinvB);
    Matrix *L_k = matrix_create(K->rows, B->cols);
    matrix_multiply(K, AinvB, L_k);
    double lk_dc = matrix_norm_frobenius(L_k);

    /* Compute observer loop gain at DC: L_o(0) */
    Matrix *A_obs = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);

    Matrix *Aobs_inv = matrix_create(n, n);
    Matrix *Aobs_copy = matrix_create_copy(A_obs);
    if (matrix_inverse(Aobs_copy, Aobs_inv) != 0) {
        matrix_free(A_inv); matrix_free(AinvB); matrix_free(L_k);
        matrix_free(A_obs); matrix_free(LC); matrix_free(Aobs_inv);
        matrix_free(Aobs_copy); return -1.0;
    }
    matrix_free(Aobs_copy);

    /* observer-based gain = K * inv(sI - A_obs) * L at s=0 */
    Matrix *AobsL = matrix_create(n, L->cols);
    matrix_multiply(Aobs_inv, L, AobsL);

    double error = 0.0;
    /* Compute relative difference measure */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < B->cols; j++) {
            double diff = fabs(L_k->data[i * B->cols + j] - AobsL->data[i * B->cols + j]);
            error += diff * diff;
        }
    }
    error = sqrt(error) / (lk_dc + 1e-10);

    matrix_free(A_inv); matrix_free(AinvB); matrix_free(L_k);
    matrix_free(A_obs); matrix_free(LC); matrix_free(Aobs_inv);
    matrix_free(AobsL);
    return error;
}

/**
 * @brief Compute observer robustness metrics summary.
 *
 * Returns a struct with key robustness indicators:
 * - gain_margin: multiplicative gain margin
 * - phase_margin: approximate phase margin (from sensitivity peak)
 * - sensitivity_peak: max |S(jw)|
 * - noise_gain: RMS noise amplification factor
 */
typedef struct {
    double gain_margin;
    double phase_margin;
    double sensitivity_peak;
    double noise_gain;
    double disk_margin;
} ObserverRobustnessMetrics;

int observer_robustness_metrics(const Matrix *A, const Matrix *C,
                                 const Matrix *L, ObserverRobustnessMetrics *metrics) {
    if (!A || !C || !L || !metrics) return -1;
    int n = A->rows;

    Matrix *A_obs = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);

    metrics->sensitivity_peak = observer_peak_sensitivity(A_obs, L);
    metrics->disk_margin = observer_disk_margin(A_obs, L, C);

    /* Phase margin estimate from sensitivity peak:
     * PM ≈ 2*arcsin(1/(2*M_s)) for M_s > 1 */
    double Ms = metrics->sensitivity_peak;
    if (Ms > 1.0) {
        metrics->phase_margin = 2.0 * asin(1.0 / (2.0 * Ms));
    } else {
        metrics->phase_margin = M_PI / 2.0; /* 90 degrees for Ms < 1 */
    }

    /* Gain margin from inverse of sensitivity peak */
    metrics->gain_margin = (Ms > 0.0) ? (1.0 / Ms) : 100.0;

    /* Noise gain = ||-A_obs^{-1} * L||_F (DC gain) */
    Matrix *A_inv = matrix_create(n, n);
    Matrix *A_copy = matrix_create_copy(A_obs);
    if (matrix_inverse(A_copy, A_inv) == 0) {
        Matrix *DC = matrix_create(n, L->cols);
        matrix_multiply(A_inv, L, DC);
        matrix_scale(DC, -1.0, DC);
        metrics->noise_gain = matrix_norm_frobenius(DC);
        matrix_free(DC);
    } else {
        metrics->noise_gain = 1e10;
    }

    matrix_free(A_obs); matrix_free(LC); matrix_free(A_inv); matrix_free(A_copy);
    return 0;
}
