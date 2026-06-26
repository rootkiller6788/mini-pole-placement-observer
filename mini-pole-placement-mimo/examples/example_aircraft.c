/**
 * @file example_aircraft.c
 * @brief Aircraft lateral dynamics — MIMO pole placement example.
 *
 * A-4D Skyhawk lateral dynamics (4 states, 2 inputs):
 *   States: [sideslip angle beta, roll rate p, yaw rate r, roll angle phi]
 *   Inputs: [aileron deflection delta_a, rudder deflection delta_r]
 *
 * Reference: McRuer, Ashkenas & Graham, "Aircraft Dynamics and
 *   Automatic Control" (Princeton, 1973).
 */

#include "mimo_pp_core.h"
#include "mimo_pp_robust.h"
#include "mimo_pp_utilities.h"
#include "mimo_pp_lyapunov.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Aircraft Lateral Dynamics: MIMO Pole Placement ===\n\n");

    /* A-4D lateral dynamics at Mach 0.4, sea level */
    int n = 4, m = 2, p = 2;
    MimoSystem ac;
    ac.n = n; ac.m = m; ac.p = p;
    ac.A = (double*)calloc((size_t)n * n, sizeof(double));
    ac.B = (double*)calloc((size_t)n * m, sizeof(double));
    ac.C = (double*)calloc((size_t)p * n, sizeof(double));
    ac.D = (double*)calloc((size_t)p * m, sizeof(double));

    /* A matrix (lateral-directional stability derivatives) */
    ac.A[0] = -0.322;  ac.A[1] = 0.052;  ac.A[2] = -0.994; ac.A[3] = 0.0645;
    ac.A[4] = -30.64;  ac.A[5] = -3.678; ac.A[6] = 0.665;  ac.A[7] = 0.0;
    ac.A[8] = 8.26;    ac.A[9] = -0.03;  ac.A[10]= -0.513;  ac.A[11]= 0.0;
    ac.A[12]= 0.0;     ac.A[13]= 1.0;    ac.A[14]= 0.0523;  ac.A[15]= 0.0;

    /* B matrix (control derivatives), row-major: n=4, m=2 => 8 entries */
    /* Row 0: B[0], B[1]; Row 1: B[2], B[3]; Row 2: B[4], B[5]; Row 3: B[6], B[7] */
    ac.B[0] = 0.0015;  ac.B[1] = -0.0235;
    ac.B[2] = -1.752;  ac.B[3] = 0.487;
    ac.B[4] = 0.023;   ac.B[5] = -0.924;
    ac.B[6] = 0.0;     ac.B[7] = 0.0;

    /* C = I (measure all states) */
    for (int i = 0; i < p; i++) ac.C[i * n + i] = 1.0;

    printf("A-4D Skyhawk lateral dynamics (4 states, 2 inputs)\n");
    printf("Open-loop eigenvalues:\n");
    Matrix Amat; Amat.rows = n; Amat.cols = n; Amat.data = ac.A;
    Eigenvalues eig_ol;
    matrix_eigenvalues(&Amat, &eig_ol);
    for (int i = 0; i < n; i++)
        printf("  lambda_%d = %.4f %+.4fi\n", i+1, eig_ol.re[i], eig_ol.im[i]);

    /* Check controllability */
    printf("\nControllability check:\n");
    bool ctrl = mimo_hautus_test(&ac, 1e-8);
    printf("  Hautus test: %s\n", ctrl ? "CONTROLLABLE" : "NOT CONTROLLABLE");

    /* Desired closed-loop poles (MIL-F-8785C Level 1 handling qualities) */
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = n;
    poles.ev_re = (double*)malloc((size_t)n * sizeof(double));
    poles.ev_im = (double*)calloc((size_t)n, sizeof(double));
    /* Dutch roll: damping 0.5, freq 3 rad/s -> roots -1.5 +/- 2.598i */
    poles.ev_re[0] = -1.5; poles.ev_im[0] = -2.598;
    poles.ev_re[1] = -1.5; poles.ev_im[1] =  2.598;
    /* Roll mode: time constant 0.5s -> pole at -2 */
    poles.ev_re[2] = -2.0; poles.ev_im[2] = 0.0;
    /* Spiral mode: slightly stable */
    poles.ev_re[3] = -0.5; poles.ev_im[3] = 0.0;

    printf("\nDesired poles (MIL-F-8785C Level 1):\n");
    for (int i = 0; i < n; i++)
        printf("  desired_%d = %.4f %+.4fi\n", i+1, poles.ev_re[i], poles.ev_im[i]);

    /* Pole placement via Ackermann */
    StateFeedbackGain gain;
    gain.m = m; gain.n = n;
    gain.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    int ret = mimo_ackermann(&ac, &poles, &gain);
    printf("\nAckermann pole placement: %s\n",
           ret == MIMO_PP_SUCCESS ? "SUCCESS" : "FAILED");

    /* Verify */
    double error;
    mimo_verify_cl_poles(&ac, &gain, &poles, &error);
    printf("Max eigenvalue placement error: %.6f\n", error);

    /* Closed-loop eigenvalues */
    double *Acl = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double bk = 0.0;
            for (int l = 0; l < m; l++)
                bk += ac.B[i * m + l] * gain.K[l * n + j];
            Acl[i * n + j] = ac.A[i * n + j] - bk;
        }
    Eigenvalues eig_cl;
    mimo_cl_eigenvalues(Acl, n, &eig_cl);
    printf("\nClosed-loop eigenvalues:\n");
    for (int i = 0; i < n; i++)
        printf("  lambda_%d = %.4f %+.4fi\n", i+1, eig_cl.re[i], eig_cl.im[i]);

    /* Gain matrix */
    printf("\nState feedback gain K:\n");
    for (int i = 0; i < m; i++) {
        printf("  [");
        for (int j = 0; j < n; j++)
            printf(" %10.4f", gain.K[i * n + j]);
        printf(" ]\n");
    }

    /* Robustness analysis */
    double cond = mimo_eigenvector_matrix_cond(Acl, n);
    printf("\nRobustness: eigenvector matrix condition = %.2f\n", cond);
    double gm = mimo_multivariable_gain_margin(&ac, &gain);
    printf("Multivariable gain margin: %.2f dB\n", gm);

    /* Decay rate */
    double dr = mimo_decay_rate(Acl, n);
    printf("Decay rate: %.4f\n", dr);

    /* Cleanup */
    free(ac.A); free(ac.B); free(ac.C); free(ac.D);
    free(eig_ol.re); free(eig_ol.im);
    free(eig_cl.re); free(eig_cl.im);
    free(poles.ev_re); free(poles.ev_im);
    free(gain.K); free(Acl);
    printf("\n=== Aircraft Example Complete ===\n");
    return 0;
}