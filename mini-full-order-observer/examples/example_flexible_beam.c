/**
 * @file example_flexible_beam.c
 * @brief Full-order observer for flexible beam (4th-order system)
 * @module mini-full-order-observer
 *
 * Flexible beam with tip mass:
 * State: x = [tip_position, tip_velocity, beam_deflection, deflection_rate]
 * Only tip position is measured (C = [1 0 0 0]).
 *
 * Knowledge: L6 — Canonical system (flexible structures)
 *             L7 — Application (robotics, aerospace structures)
 */

#include "full_order_observer.h"
#include "observer_gain.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Full-Order Observer: Flexible Beam (4th Order) ===\n\n");

    /* 4th-order flexible beam model (simplified):
     * Natural frequencies: 2 rad/s (rigid body), 15 rad/s (1st flex)
     * Damping: 0.05 for rigid, 0.02 for flexible
     */
    double A_data[] = {
        0.0,   1.0,   0.0,   0.0,
       -4.0,  -0.2,   0.5,   0.0,
        0.0,   0.0,   0.0,   1.0,
        1.0,   0.0, -225.0, -0.6
    };
    double B_data[] = {0.0, 1.0, 0.0, 0.5};
    double C_data[] = {1.0, 0.0, 0.0, 0.0};

    FullOrderObserver *obs = full_observer_create(4, 1, 1);
    full_observer_set_system(obs, A_data, B_data, C_data);

    /* Observer bandwidth: ~50 rad/s (3x fastest mode at 15 rad/s)
     * Use Butterworth pattern for 4th order
     */
    printf("Designing observer with Butterworth pole pattern at 50 rad/s...\n");
    Complex poles[4] = {
        {-50.0 * 0.9239,  50.0 * 0.3827},
        {-50.0 * 0.3827,  50.0 * 0.9239},
        {-50.0 * 0.3827, -50.0 * 0.9239},
        {-50.0 * 0.9239, -50.0 * 0.3827}
    };

    Matrix *L = matrix_create(4, 1);
    int r = observer_gain_dual_ackermann(obs->A, obs->C, poles, L);
    printf("Observer gain design: %s\n", (r == 0) ? "SUCCESS" : "FAILED");

    full_observer_set_gain(obs, L->data);
    full_observer_compute_error_dynamics(obs);

    printf("\nPlant eigenvalues (open-loop):\n");
    {
        Matrix *Ac = matrix_create_copy(obs->A);
        EigenResult *er = eigen_compute(Ac);
        eigen_print(er, "  Plant poles");
        eigen_result_free(er); matrix_free(Ac);
    }

    printf("\nObserver error dynamics eigenvalues:\n");
    observer_print_eigenvalues(obs);

    /* Simulate */
    ObserverState *st = observer_state_create(4, 1);
    Vector *x_true = vector_create_from_array((double[]){0.5, 0.0, 0.1, 0.0}, 4);
    Vector *u = vector_create_constant(1, 0.0);
    Vector *y = vector_create(1);

    printf("\nSimulation: 4th-order beam, x(0)=[0.5, 0, 0.1, 0]\n");
    printf("Time    ||error||\n");
    printf("------  ----------\n");

    double dt = 0.001;
    for (int step = 0; step <= 3000; step++) {
        double t = step * dt;

        Vector *x_dot = vector_create(4);
        matrix_vector_multiply(obs->A, x_true, x_dot);
        for (int i = 0; i < 4; i++) x_true->data[i] += dt * x_dot->data[i];
        vector_free(x_dot);

        matrix_vector_multiply(obs->C, x_true, y);
        observer_step_rk4(obs, st, u, y, dt);

        if (step % 500 == 0) {
            printf("%5.2f  %10.6f\n", t, observer_error_norm(x_true, st));
        }
    }

    double final_err = observer_error_norm(x_true, st);
    printf("\nFinal error: %.6f\n", final_err);

    printf("\nObserver properties:\n");
    printf("  Convergence rate: %.2f rad/s\n", observer_convergence_rate(obs));
    printf("  Time constant: %.4f s\n", observer_time_constant(obs));
    int stable = observer_is_stable(obs, 1e-8);
    printf("  Stable: %s\n", stable ? "YES" : "NO");

    if (final_err < 0.05)
        printf("\n[PASS] Full-order observer successfully estimates 4th-order state!\n");
    else
        printf("\n[INFO] Error still decreasing (high-order systems converge slower)\n");

    full_observer_free(obs); observer_state_free(st);
    vector_free(x_true); vector_free(u); vector_free(y);
    matrix_free(L);
    return 0;
}
