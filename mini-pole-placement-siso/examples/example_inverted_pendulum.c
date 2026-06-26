/**
 * @file example_inverted_pendulum.c
 * @brief Example: Pole Placement for Inverted Pendulum (L6 Canonical System)
 *
 * Classic inverted pendulum on a cart problem.
 * Linearized model around upright equilibrium:
 *
 *   State x = [cart_position, cart_velocity, pendulum_angle, pendulum_angular_velocity]
 *   Input u = cart force
 *
 *   A = [0 1 0      0; 0 0 -mg/M   0; 0 0 0       1; 0 0 (M+m)g/(Ml) 0]
 *   B = [0; 1/M; 0; -1/(Ml)]
 *
 * System is unstable (poles at 0, 0, +/- sqrt(g/l)) and controllable.
 * Pole placement designs a stabilizing state feedback.
 *
 * Reference: Ogata, "Modern Control Engineering", 5th ed., Chapter 12.
 */

#include "pole_placement.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Inverted Pendulum Pole Placement ===\n\n");

    /* Physical parameters */
    const double M = 1.0;    /* cart mass (kg) */
    const double m = 0.1;    /* pendulum mass (kg) */
    const double l = 0.5;    /* pendulum length (m) */
    const double g = 9.81;   /* gravity (m/s^2) */

    /* Linearized system matrices */
    siso_system_t sys = siso_system_alloc(4);
    sys.A[0*4+0] = 0.0;  sys.A[0*4+1] = 1.0;  sys.A[0*4+2] = 0.0;             sys.A[0*4+3] = 0.0;
    sys.A[1*4+0] = 0.0;  sys.A[1*4+1] = 0.0;  sys.A[1*4+2] = -m*g/M;          sys.A[1*4+3] = 0.0;
    sys.A[2*4+0] = 0.0;  sys.A[2*4+1] = 0.0;  sys.A[2*4+2] = 0.0;             sys.A[2*4+3] = 1.0;
    sys.A[3*4+0] = 0.0;  sys.A[3*4+1] = 0.0;  sys.A[3*4+2] = (M+m)*g/(M*l);   sys.A[3*4+3] = 0.0;

    sys.B[0] = 0.0; sys.B[1] = 1.0/M; sys.B[2] = 0.0; sys.B[3] = -1.0/(M*l);

    printf("System order n = %d\n", sys.n);
    printf("Open-loop A matrix:\n");
    mat_print(sys.A, 4, 4);

    /* Check controllability */
    controllability_t ctrl = controllability_alloc(4);
    controllability_matrix(&sys, &ctrl);
    printf("\nControllable: %s (det(C) = %.6e, cond = %.2e)\n",
           ctrl.is_controllable ? "YES" : "NO", ctrl.det, ctrl.cond_number);

    /* Desired closed-loop poles: Butterworth-like */
    /* Place poles at -2, -3, -2+2j, -2-2j for good damping */
    pole_spec_t poles = pole_spec_alloc(4);
    poles.real_part[0] = -2.0; poles.imag_part[0] = 0.0;
    poles.real_part[1] = -3.0; poles.imag_part[1] = 0.0;
    poles.real_part[2] = -2.0; poles.imag_part[2] = 2.0;
    poles.real_part[3] = -2.0; poles.imag_part[3] = -2.0;

    printf("\nDesired poles:\n");
    for (int i = 0; i < 4; i++)
        printf("  s%d = %.2f %+.2fj\n", i+1, poles.real_part[i], poles.imag_part[i]);

    /* Ackermann pole placement */
    placement_result_t res = placement_result_alloc(4);
    int ret = ackermann_pole_placement(&sys, &poles, &res);

    if (ret == 0 && res.success) {
        printf("\nAckermann Pole Placement SUCCESS\n");
        printf("Feedback gain K = [");
        for (int i = 0; i < 4; i++) printf("%.4f%s", res.K[i], (i<3)?", ":"");
        printf("]\n");
        printf("Placement error: %.2e\n", res.max_error);
        printf("Controllability condition number: %.2e\n", res.condition_number);

        printf("\nAchieved closed-loop poles:\n");
        for (int i = 0; i < 4; i++)
            printf("  s%d = %.6f %+.6fj\n", i+1,
                   res.achieved_poles_real[i], res.achieved_poles_imag[i]);
    } else {
        printf("\nPole placement FAILED\n");
    }

    /* Also try Bass-Gura for comparison */
    placement_result_t res2 = placement_result_alloc(4);
    int ret2 = bass_gura_pole_placement(&sys, &poles, &res2);
    if (ret2 == 0 && res2.success) {
        printf("\nBass-Gura: K = [");
        for (int i = 0; i < 4; i++) printf("%.4f%s", res2.K[i], (i<3)?", ":"");
        printf("], error=%.2e\n", res2.max_error);
    }

    /* Eigenvalue sensitivity analysis */
    printf("\nEigenvalue Sensitivity (L8 - Robustness):\n");
    double sens[4];
    eigenvalue_sensitivity(res.achieved_poles_real, 4,
                           res.achieved_poles_real, res.achieved_poles_imag, sens);
    for (int i = 0; i < 4; i++)
        printf("  lambda%d sensitivity = %.4f\n", i+1, sens[i]);

    placement_result_free(&res);
    placement_result_free(&res2);
    pole_spec_free(&poles);
    controllability_free(&ctrl);
    siso_system_free(&sys);

    return 0;
}
