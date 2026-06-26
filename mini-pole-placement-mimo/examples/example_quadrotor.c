/**
 * @file example_quadrotor.c
 * @brief Quadrotor attitude control — MIMO pole placement.
 *
 * Quadrotor attitude dynamics (3 states per axis, simplified):
 *   States: [roll phi, roll rate p, pitch theta, pitch rate q,
 *            yaw psi, yaw rate r]
 *   Inputs: [differential thrust tau_phi, tau_theta, tau_psi]
 *
 * Decoupled 3-axis model with 6 states, 3 inputs.
 */

#include "mimo_pp_core.h"
#include "mimo_pp_utilities.h"
#include "mimo_pp_eigenstructure.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Quadrotor Attitude Control: MIMO Pole Placement ===\n\n");
    int n = 6, m = 3, p = 6;
    MimoSystem quad;
    quad.n = n; quad.m = m; quad.p = p;
    quad.A = (double*)calloc((size_t)n * n, sizeof(double));
    quad.B = (double*)calloc((size_t)n * m, sizeof(double));
    quad.C = (double*)calloc((size_t)p * n, sizeof(double));
    quad.D = (double*)calloc((size_t)p * m, sizeof(double));

    /* Decoupled dynamics: 3 independent double integrators
       Jx=0.03, Jy=0.03, Jz=0.05 kg*m^2 */
    /* Roll axis: [phi; p] */
    quad.A[0 * n + 1] = 1.0;
    quad.B[0 * m + 0] = 0.0;  quad.B[1 * m + 0] = 1.0 / 0.03;
    /* Pitch axis: [theta; q] */
    quad.A[2 * n + 3] = 1.0;
    quad.B[2 * m + 1] = 0.0;  quad.B[3 * m + 1] = 1.0 / 0.03;
    /* Yaw axis: [psi; r] */
    quad.A[4 * n + 5] = 1.0;
    quad.B[4 * m + 2] = 0.0;  quad.B[5 * m + 2] = 1.0 / 0.05;

    for (int i = 0; i < p; i++) quad.C[i * n + i] = 1.0;

    printf("Open-loop eigenvalues (double integrators at origin):\n");
    printf("  6 poles at s = 0 (marginally stable)\n");

    /* Desired pole locations: each axis with natural freq 5 rad/s, damping 0.8 */
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = n;
    poles.ev_re = (double*)malloc((size_t)n * sizeof(double));
    poles.ev_im = (double*)malloc((size_t)n * sizeof(double));
    double wn = 5.0, zeta = 0.8;
    double sig = -zeta * wn, wd = wn * sqrt(1.0 - zeta * zeta);
    for (int axis = 0; axis < 3; axis++) {
        poles.ev_re[axis * 2] = sig;     poles.ev_im[axis * 2] = -wd;
        poles.ev_re[axis * 2 + 1] = sig; poles.ev_im[axis * 2 + 1] = wd;
    }

    printf("Desired poles: wn=5.0, zeta=0.8 => %.2f +/- %.2fj (per axis)\n\n", sig, wd);

    /* Pole placement using Ackermann */
    StateFeedbackGain gain;
    gain.m = m; gain.n = n;
    gain.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;

    int ret = mimo_ackermann(&quad, &poles, &gain);
    printf("Ackermann placement: %s\n", ret == MIMO_PP_SUCCESS ? "OK" : "FAIL");

    /* Verify */
    double error;
    mimo_verify_cl_poles(&quad, &gain, &poles, &error);
    printf("Pole placement error: %.6e\n", error);

    /* Gain matrix */
    printf("\nFeedback gain K (3 inputs x 6 states):\n");
    for (int i = 0; i < m; i++) {
        printf("  K%d = [", i);
        for (int j = 0; j < n; j++) printf(" %8.2f", gain.K[i * n + j]);
        printf(" ]\n");
    }

    /* Closed-loop eigenvalues */
    double *Acl = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double bk = 0.0;
            for (int l = 0; l < m; l++) bk += quad.B[i * m + l] * gain.K[l * n + j];
            Acl[i * n + j] = quad.A[i * n + j] - bk;
        }
    Eigenvalues eig_cl;
    mimo_cl_eigenvalues(Acl, n, &eig_cl);
    printf("\nClosed-loop eigenvalues:\n");
    for (int i = 0; i < n; i++)
        printf("  %.4f %+.4fi\n", eig_cl.re[i], eig_cl.im[i]);

    /* Stability check */
    bool stable = mimo_is_closed_loop_stable(Acl, n, 0.1);
    printf("Stable: %s\n", stable ? "YES" : "NO");

    free(quad.A); free(quad.B); free(quad.C); free(quad.D);
    free(poles.ev_re); free(poles.ev_im);
    free(gain.K); free(Acl);
    free(eig_cl.re); free(eig_cl.im);
    printf("\n=== Quadrotor Example Complete ===\n");
    return 0;
}