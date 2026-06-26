/**
 * @file example_robot_arm.c
 * @brief 2-DOF robot arm — MIMO pole placement with eigenstructure.
 *
 * Two-link planar robot arm (4 states, 2 inputs):
 *   States: [theta1, theta1_dot, theta2, theta2_dot]
 *   Inputs: [torque1, torque2]
 *
 * Uses eigenstructure assignment to shape transient response.
 */

#include "mimo_pp_core.h"
#include "mimo_pp_eigenstructure.h"
#include "mimo_pp_utilities.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== 2-DOF Robot Arm: MIMO Eigenstructure Assignment ===\n\n");
    int n = 4, m = 2, p = 2;
    MimoSystem arm;
    arm.n = n; arm.m = m; arm.p = p;
    arm.A = (double*)calloc((size_t)n * n, sizeof(double));
    arm.B = (double*)calloc((size_t)n * m, sizeof(double));
    arm.C = (double*)calloc((size_t)p * n, sizeof(double));
    arm.D = (double*)calloc((size_t)p * m, sizeof(double));

    /* Linearized 2-DOF arm: double integrators with coupling */
    arm.A[0*n+1] = 1.0;  arm.A[2*n+3] = 1.0;
    /* Inertia matrix inverse: M^{-1} = [3, -1; -1, 2] (simplified) */
    double M11 = 3.0, M12 = -1.0, M21 = -1.0, M22 = 2.0;
    arm.B[1*m+0] = M11; arm.B[1*m+1] = M12;
    arm.B[3*m+0] = M21; arm.B[3*m+1] = M22;
    for (int i = 0; i < p; i++) arm.C[i * n + i] = 1.0;

    printf("2-DOF planar robot arm: 4 states, 2 torques\n\n");

    /* Desired poles for each joint */
    Eigenvalues desired_poles;
    desired_poles.n = n;
    desired_poles.re = (double*)malloc((size_t)n * sizeof(double));
    desired_poles.im = (double*)calloc((size_t)n, sizeof(double));
    desired_poles.re[0] = -3.0; desired_poles.re[1] = -4.0;
    desired_poles.re[2] = -5.0; desired_poles.re[3] = -6.0;
    printf("Desired poles: %.1f, %.1f, %.1f, %.1f\n\n",
           desired_poles.re[0], desired_poles.re[1],
           desired_poles.re[2], desired_poles.re[3]);

    /* Eigenstructure assignment for minimal coupling */
    StateFeedbackGain gain;
    gain.m = m; gain.n = n;
    gain.K = (double*)calloc((size_t)m * n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;

    int ret = mimo_minimum_coupling_eigenstructure(&arm, &desired_poles, &gain);
    printf("Minimum coupling eigenstructure: %s\n",
           ret == MIMO_PP_SUCCESS ? "OK" : "FAIL");

    /* Verify */
    PoleSpec check;
    check.type = POLE_SPEC_EIGENVALUES; check.n = n;
    check.ev_re = desired_poles.re; check.ev_im = desired_poles.im;
    double error;
    mimo_verify_cl_poles(&arm, &gain, &check, &error);
    printf("Pole placement error: %.6e\n", error);

    /* Compute RGA to check decoupling */
    Matrix *rga = matrix_alloc(m, m);
    mimo_closed_loop_rga(&arm, &gain, rga);
    printf("\nClosed-loop RGA at DC:\n");
    for (int i = 0; i < m; i++) {
        printf("  [");
        for (int j = 0; j < m; j++)
            printf(" %8.4f", rga->data[i * m + j]);
        printf(" ]\n");
    }
    printf("(Values near 1 on diagonal = good decoupling)\n");

    /* Gain matrix */
    printf("\nFeedback gain K:\n");
    for (int i = 0; i < m; i++) {
        printf("  [");
        for (int j = 0; j < n; j++) printf(" %8.3f", gain.K[i * n + j]);
        printf(" ]\n");
    }

    /* Reconstructed closed-loop eigenvalues */
    double *Acl = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double bk = 0.0;
            for (int l = 0; l < m; l++) bk += arm.B[i * m + l] * gain.K[l * n + j];
            Acl[i * n + j] = arm.A[i * n + j] - bk;
        }
    Eigenvalues eig_cl;
    mimo_cl_eigenvalues(Acl, n, &eig_cl);
    printf("\nClosed-loop eigenvalues:\n");
    for (int i = 0; i < n; i++)
        printf("  %.4f %+.4fi\n", eig_cl.re[i], eig_cl.im[i]);

    free(arm.A); free(arm.B); free(arm.C); free(arm.D);
    free(desired_poles.re); free(desired_poles.im);
    free(gain.K); free(Acl);
    free(eig_cl.re); free(eig_cl.im);
    matrix_free(rga);
    printf("\n=== Robot Arm Example Complete ===\n");
    return 0;
}