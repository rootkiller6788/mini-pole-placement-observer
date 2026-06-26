/**
 * @file example_mass_spring.c
 * @brief Example: Mass-Spring-Damper with Observer (L6 Canonical)
 *
 * Mass-spring-damper system:
 *   m * d2x/dt2 + c * dx/dt + k * x = u
 *
 * State-space:
 *   x1 = position, x2 = velocity
 *   A = [0, 1; -k/m, -c/m]
 *   B = [0; 1/m]
 *   C = [1, 0]  (measure position only)
 *
 * Demonstrates observer-based output feedback for a mechanical system.
 */

#include "pole_placement.h"
#include "observer.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Mass-Spring-Damper Observer Control ===\n\n");

    /* Parameters */
    const double m = 1.0;  /* mass (kg) */
    const double k = 10.0; /* spring constant (N/m) */
    const double c = 0.5;  /* damping (N*s/m) */

    siso_system_t sys = siso_system_alloc(2);
    sys.A[0*2+0] = 0.0;       sys.A[0*2+1] = 1.0;
    sys.A[1*2+0] = -k/m;      sys.A[1*2+1] = -c/m;
    sys.B[0] = 0.0;           sys.B[1] = 1.0/m;
    sys.C[0] = 1.0;           sys.C[1] = 0.0;

    printf("System: m=%.1f kg, k=%.1f N/m, c=%.1f N*s/m\n", m, k, c);
    printf("Natural frequency: %.2f rad/s\n", sqrt(k/m));
    printf("Damping ratio: %.3f\n", c / (2.0 * sqrt(m*k)));

    /* Open-loop eigenvalues */
    double ol_re[2], ol_im[2];
    mat_eigen_qr(sys.A, 2, ol_re, ol_im, 200, 1e-12);
    printf("Open-loop poles: %.3f %+.3fj, %.3f %+.3fj\n",
           ol_re[0], ol_im[0], ol_re[1], ol_im[1]);

    printf("\nControllable: %s\n", is_controllable(&sys) ? "YES" : "NO");
    printf("Observable: %s\n", is_observable(sys.A, sys.C, 2) ? "YES" : "NO");

    /* Controller: place poles at -3, -4 (critical damping) */
    pole_spec_t cpoles = pole_spec_alloc(2);
    cpoles.real_part[0] = -3.0; cpoles.imag_part[0] = 0.0;
    cpoles.real_part[1] = -4.0; cpoles.imag_part[1] = 0.0;

    placement_result_t cres = placement_result_alloc(2);
    ackermann_pole_placement(&sys, &cpoles, &cres);
    printf("\nController K = [%.4f, %.4f]\n", cres.K[0], cres.K[1]);

    /* Observer: place poles at -9, -12 (3x faster) */
    observer_pole_spec_t opoles;
    opoles.real_part = (double*)calloc(2, sizeof(double));
    opoles.imag_part = (double*)calloc(2, sizeof(double));
    opoles.n = 2;
    opoles.real_part[0] = -9.0; opoles.real_part[1] = -12.0;

    observer_gain_t ogain = observer_gain_alloc(2);
    dual_observer_gain_via_ackermann(sys.A, sys.C, 2, &opoles, &ogain);
    printf("Observer L = [%.4f, %.4f]\n", ogain.L[0], ogain.L[1]);

    /* Simulate a few steps with the observer */
    full_order_observer_t fobs = full_order_observer_alloc(2);
    full_order_observer_init(sys.A, sys.B, sys.C, 2, ogain.L, &fobs);

    printf("\nSimulation (10 steps, dt=0.05s):\n");
    printf("Step  |  x1_hat  |  x2_hat  |  y_true  |  y_hat\n");
    printf("------+----------+----------+----------+----------\n");

    double x_true[2] = {1.0, 0.0}; /* initial displacement */
    double y_true, y_hat, u = 0.0;

    for (int step = 0; step <= 10; step++) {
        /* Measurement */
        y_true = sys.C[0]*x_true[0] + sys.C[1]*x_true[1];

        /* Update observer */
        full_order_observer_update(&fobs, &u, &y_true, 0.05);

        /* Estimated output */
        y_hat = sys.C[0]*fobs.x_hat[0] + sys.C[1]*fobs.x_hat[1];

        if (step == 0 || step == 5 || step == 10)
            printf(" %3d  | %8.4f | %8.4f | %8.4f | %8.4f\n",
                   step, fobs.x_hat[0], fobs.x_hat[1], y_true, y_hat);

        /* Plant dynamics (open-loop for demo) */
        double dx[2];
        dx[0] = sys.A[0]*x_true[0] + sys.A[1]*x_true[1] + sys.B[0]*u;
        dx[1] = sys.A[2]*x_true[0] + sys.A[3]*x_true[1] + sys.B[1]*u;
        x_true[0] += 0.05 * dx[0];
        x_true[1] += 0.05 * dx[1];
    }

    /* Cleanup */
    full_order_observer_free(&fobs);
    observer_gain_free(&ogain);
    free(opoles.real_part); free(opoles.imag_part);
    placement_result_free(&cres);
    pole_spec_free(&cpoles);
    siso_system_free(&sys);

    return 0;
}
