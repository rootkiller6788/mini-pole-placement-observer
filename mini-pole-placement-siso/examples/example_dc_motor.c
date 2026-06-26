/**
 * @file example_dc_motor.c
 * @brief Example: DC Motor Observer and Pole Placement (L6 Canonical System)
 *
 * DC motor model:
 *   State x = [angular_velocity, armature_current]
 *   Input u = armature_voltage
 *   Output y = angular_velocity (measured)
 *
 *   A = [-Bm/J,  Kt/J; -Kb/L, -R/L]
 *   B = [0; 1/L]
 *   C = [1, 0]
 *
 * Reference: K. Ogata, "Modern Control Engineering", 5th ed.
 */

#include "pole_placement.h"
#include "observer.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor Observer-Based Control ===\n\n");

    /* DC motor parameters (generic small motor) */
    const double R = 2.0;    /* armature resistance (Ohm) */
    const double L = 0.5;    /* armature inductance (H) */
    const double Kb = 0.1;   /* back-EMF constant (V*s/rad) */
    const double Kt = 0.1;   /* torque constant (N*m/A) */
    const double J = 0.02;   /* rotor inertia (kg*m^2) */
    const double Bm = 0.01;  /* viscous friction (N*m*s/rad) */

    siso_system_t sys = siso_system_alloc(2);
    sys.A[0*2+0] = -Bm/J;  sys.A[0*2+1] = Kt/J;
    sys.A[1*2+0] = -Kb/L;  sys.A[1*2+1] = -R/L;
    sys.B[0] = 0.0;        sys.B[1] = 1.0/L;
    sys.C[0] = 1.0;        sys.C[1] = 0.0;

    printf("DC Motor Parameters:\n");
    printf("  R=%.2f Ohm, L=%.2f H, Kt=Kb=%.2f, J=%.3f, Bm=%.3f\n",
           R, L, Kt, J, Bm);
    printf("  A = [%.3f %.3f; %.3f %.3f]\n",
           sys.A[0], sys.A[1], sys.A[2], sys.A[3]);
    printf("  B = [%.3f; %.3f]\n", sys.B[0], sys.B[1]);

    /* Open-loop poles */
    double ol_real[2], ol_imag[2];
    mat_eigen_qr(sys.A, 2, ol_real, ol_imag, 200, 1e-12);
    printf("  Open-loop poles: %.3f %+.3fj, %.3f %+.3fj\n",
           ol_real[0], ol_imag[0], ol_real[1], ol_imag[1]);

    /* Controllability check */
    printf("\nControllable: %s\n", is_controllable(&sys) ? "YES" : "NO");
    printf("Observable: %s\n", is_observable(sys.A, sys.C, 2) ? "YES" : "NO");

    /* Controller design: place poles at -5, -6 */
    pole_spec_t c_poles = pole_spec_alloc(2);
    c_poles.real_part[0] = -5.0; c_poles.imag_part[0] = 0.0;
    c_poles.real_part[1] = -6.0; c_poles.imag_part[1] = 0.0;

    placement_result_t c_res = placement_result_alloc(2);
    if (ackermann_pole_placement(&sys, &c_poles, &c_res) == 0 && c_res.success) {
        printf("\nController gain K = [%.4f, %.4f]\n", c_res.K[0], c_res.K[1]);
        printf("Achieved poles: %.4f, %.4f (error=%.2e)\n",
               c_res.achieved_poles_real[0], c_res.achieved_poles_real[1],
               c_res.max_error);
    }

    /* Observer design: place poles at -15, -18 (3x faster) */
    observer_pole_spec_t o_poles;
    o_poles.real_part = (double*)calloc(2, sizeof(double));
    o_poles.imag_part = (double*)calloc(2, sizeof(double));
    o_poles.n = 2;
    o_poles.real_part[0] = -15.0; o_poles.real_part[1] = -18.0;

    observer_gain_t o_gain = observer_gain_alloc(2);
    if (dual_observer_gain_via_ackermann(sys.A, sys.C, 2, &o_poles, &o_gain) == 0
        && o_gain.is_valid) {
        printf("\nObserver gain L = [%.4f, %.4f]\n", o_gain.L[0], o_gain.L[1]);

        double o_re[2], o_im[2];
        observer_eigenvalue_check(o_gain.A_observer, 2, o_re, o_im);
        printf("Observer poles: %.4f, %.4f\n", o_re[0], o_re[1]);

        double conv, settle;
        observer_convergence_rate(o_gain.A_observer, 2, &conv, &settle);
        printf("Convergence rate: %.2f rad/s (settling time: %.3f s)\n",
               conv, settle);
    }

    /* Cleanup */
    observer_gain_free(&o_gain);
    free(o_poles.real_part); free(o_poles.imag_part);
    placement_result_free(&c_res);
    pole_spec_free(&c_poles);
    siso_system_free(&sys);

    return 0;
}
