/**
 * @file example_f16.c
 * @brief F-16 short-period dynamics — Robust MIMO pole placement.
 *
 * F-16 Fighting Falcon short-period longitudinal model
 * at Mach 0.8, 20,000 ft.
 *
 * States: [angle of attack alpha, pitch rate q]
 * Inputs: [elevator deflection delta_e, flaperon deflection delta_f]
 *
 * Reference: Stevens & Lewis, "Aircraft Control and Simulation" (2003).
 */

#include "mimo_pp_core.h"
#include "mimo_pp_robust.h"
#include "mimo_pp_utilities.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== F-16 Short-Period: Robust MIMO Pole Placement ===\n\n");
    int n = 2, m = 2, p = 2;
    MimoSystem f16;
    f16.n = n; f16.m = m; f16.p = p;
    f16.A = (double*)calloc((size_t)n * n, sizeof(double));
    f16.B = (double*)calloc((size_t)n * m, sizeof(double));
    f16.C = (double*)calloc((size_t)p * n, sizeof(double));
    f16.D = (double*)calloc((size_t)p * m, sizeof(double));

    /* F-16 short-period stability derivatives */
    f16.A[0] = -1.01887;  f16.A[1] = 0.90506;
    f16.A[2] = 0.82225;   f16.A[3] = -1.07741;

    /* Control derivatives: elevator + flaperon */
    f16.B[0] = -0.00215;  f16.B[1] = -0.001;
    f16.B[2] = -0.17555;  f16.B[3] = -0.08;

    for (int i = 0; i < p; i++) f16.C[i * n + i] = 1.0;

    printf("Open-loop eigenvalues:\n");
    Matrix Am; Am.rows = n; Am.cols = n; Am.data = f16.A;
    Eigenvalues eig_ol;
    matrix_eigenvalues(&Am, &eig_ol);
    printf("  short-period: %.4f %+.4fi\n", eig_ol.re[0], eig_ol.im[0]);
    printf("  short-period: %.4f %+.4fi\n\n", eig_ol.re[1], eig_ol.im[1]);

    /* Desired handling qualities: damping 0.7, freq 5 rad/s */
    double wn = 5.0, zeta = 0.7;
    double sig = -zeta * wn, wd = wn * sqrt(1.0 - zeta * zeta);
    printf("Desired: wn=5.0, zeta=0.7 => %.2f +/- %.2fj\n\n", sig, wd);

    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = n;
    poles.ev_re = (double*)malloc((size_t)n * sizeof(double));
    poles.ev_im = (double*)malloc((size_t)n * sizeof(double));
    poles.ev_re[0] = sig; poles.ev_im[0] = -wd;
    poles.ev_re[1] = sig; poles.ev_im[1] = wd;

    /* Test all three methods */
    printf("--- Method 1: Ackermann ---\n");
    StateFeedbackGain gain1;
    gain1.m = m; gain1.n = n;
    gain1.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain1.N = NULL; gain1.has_precomp = false;
    int r1 = mimo_ackermann(&f16, &poles, &gain1);
    double e1;
    mimo_verify_cl_poles(&f16, &gain1, &poles, &e1);
    printf("Result: %s, error=%.2e\n", r1==0?"OK":"FAIL", e1);

    printf("\n--- Method 2: Bass-Gura ---\n");
    StateFeedbackGain gain2;
    gain2.m = m; gain2.n = n;
    gain2.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain2.N = NULL; gain2.has_precomp = false;
    int r2 = mimo_bass_gura(&f16, &poles, &gain2);
    double e2;
    mimo_verify_cl_poles(&f16, &gain2, &poles, &e2);
    printf("Result: %s, error=%.2e\n", r2==0?"OK":"FAIL", e2);

    printf("\n--- Method 3: KNV Robust ---\n");
    StateFeedbackGain gain3;
    gain3.m = m; gain3.n = n;
    gain3.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain3.N = NULL; gain3.has_precomp = false;
    KnvState knv;
    int r3 = mimo_knv_solve(&f16, &poles, &gain3, &knv);
    double e3;
    mimo_verify_cl_poles(&f16, &gain3, &poles, &e3);
    printf("Result: %s, iterations=%d, error=%.2e, cond=%.2f\n",
           r3==0?"OK":"FAIL", knv.iteration, e3,
           knv.converged ? matrix_condition(
             &(Matrix){.rows=n,.cols=n,.data=knv.X}) : -1.0);

    /* Compare norms */
    double n1 = 0, n2 = 0, n3 = 0;
    for (int i = 0; i < m*n; i++) {
        n1 += gain1.K[i]*gain1.K[i];
        n2 += gain2.K[i]*gain2.K[i];
        n3 += gain3.K[i]*gain3.K[i];
    }
    printf("\n||K||_F comparison:\n");
    printf("  Ackermann: %.4f\n", sqrt(n1));
    printf("  Bass-Gura: %.4f\n", sqrt(n2));
    printf("  KNV Robust: %.4f\n", sqrt(n3));

    /* Gain margins */
    printf("\nGain margins:\n");
    printf("  Ackermann: %.2f dB\n", mimo_multivariable_gain_margin(&f16, &gain1));
    printf("  KNV:       %.2f dB\n", mimo_multivariable_gain_margin(&f16, &gain3));

    free(f16.A); free(f16.B); free(f16.C); free(f16.D);
    free(eig_ol.re); free(eig_ol.im);
    free(poles.ev_re); free(poles.ev_im);
    free(gain1.K); free(gain2.K); free(gain3.K);
    free(knv.X); free(knv.Lambda);
    printf("\n=== F-16 Example Complete ===\n");
    return 0;
}