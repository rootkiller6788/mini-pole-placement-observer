/**
 * @file example_dc_motor_observer.c
 * @brief Full-order observer for DC motor — velocity estimation from position
 * @module mini-full-order-observer
 *
 * DC motor model:
 *   d/dt [theta; omega] = [0 1; 0 -a] * [theta; omega] + [0; b] * u
 *   y = [1 0] * [theta; omega]  (only angle measured)
 *
 * The full-order observer estimates both angle and angular velocity.
 *
 * Knowledge: L6 — Canonical system (DC motor with encoder-only feedback)
 *             L7 — Application (automotive EPS, servo control)
 */

#include "full_order_observer.h"
#include "observer_gain.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Full-Order Observer: DC Motor ===\n\n");

    /* DC motor parameters:
     *   J = 0.01 kg.m^2  (rotor inertia)
     *   b = 0.1 N.m.s    (damping)
     *   K = 0.01 N.m/A   (torque constant)
     *   R = 1 ohm        (resistance)
     *   L = 0.5 H        (inductance)
     *
     * State: x = [angle (rad); angular velocity (rad/s)]
     * A = [0  1; 0  -b/J - K^2/(J*R)] = [0  1; 0  -11]
     * B = [0; K/(J*R)] = [0; 1]
     * C = [1 0]  (only angle measured)
     */

    double A_data[] = {0.0, 1.0, 0.0, -11.0};
    double B_data[] = {0.0, 1.0};
    double C_data[] = {1.0, 0.0};

    /* Design full-order observer
     * Controller bandwidth: ~2 rad/s
     * Observer bandwidth: 5x faster = 10 rad/s
     */
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    full_observer_set_system(obs, A_data, B_data, C_data);

    /* Observer poles at {-10+3j, -10-3j} (natural freq 10.44, damping 0.96) */
    Complex poles[2] = {{-10.0, 3.0}, {-10.0, -3.0}};
    Matrix *L = matrix_create(2, 1);
    observer_gain_dual_ackermann(obs->A, obs->C, poles, L);
    full_observer_set_gain(obs, L->data);
    full_observer_compute_error_dynamics(obs);

    printf("Plant: A=[0 1; 0 -11], B=[0; 1], C=[1 0]\n");
    printf("Observer poles: -10 +/- 3j (omega_n=10.44, zeta=0.96)\n");
    matrix_print(L, "Observer gain L");
    printf("\n");

    observer_print_eigenvalues(obs);

    /* Simulate: true state starts at [1.0, 0.0], estimate starts at [0.0, 0.0] */
    ObserverState *st = observer_state_create(2, 1);
    double x0[] = {0.0, 0.0};
    observer_state_set_initial(st, x0);

    /* True initial state */
    Vector *x_true = vector_create_from_array((double[]){1.0, 0.0}, 2);
    Vector *u = vector_create_constant(1, 0.0);
    Vector *y = vector_create(1);

    printf("\nSimulation: x(0)=[1.0, 0.0], x_hat(0)=[0.0, 0.0]\n");
    printf("Step  |  x1_true  |  x1_hat  |  x2_true  |  x2_hat  |  ||error||\n");
    printf("------|-----------|----------|-----------|----------|-----------\n");

    double dt = 0.005;
    for (int step = 0; step <= 200; step++) {
        double t = step * dt;

        /* True plant simulation (forward Euler) */
        Vector *x_dot = vector_create(2);
        matrix_vector_multiply(obs->A, x_true, x_dot);
        for (int i = 0; i < 2; i++) x_true->data[i] += dt * x_dot->data[i];
        vector_free(x_dot);

        /* Measurement */
        matrix_vector_multiply(obs->C, x_true, y);

        /* Observer step */
        observer_step_rk4(obs, st, u, y, dt);

        if (step % 40 == 0) {
            double err = observer_error_norm(x_true, st);
            printf(" %3d  | %9.4f | %8.4f | %9.4f | %8.4f | %9.6f\n",
                   step, x_true->data[0], st->x_hat->data[0],
                   x_true->data[1], st->x_hat->data[1], err);
        }
    }

    /* Check final convergence */
    double final_error = observer_error_norm(x_true, st);
    printf("\nFinal estimation error norm: %.6f\n", final_error);
    printf("Convergence rate: %.3f rad/s\n", observer_convergence_rate(obs));
    printf("Time constant: %.3f s\n", observer_time_constant(obs));

    if (final_error < 0.01)
        printf("\n[PASS] Observer successfully estimates motor velocity!\n");
    else
        printf("\n[INFO] Error still converging (increase simulation time)\n");

    full_observer_free(obs);
    observer_state_free(st);
    vector_free(x_true); vector_free(u); vector_free(y);
    matrix_free(L);
    return 0;
}
