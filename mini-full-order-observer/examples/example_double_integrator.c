/**
 * @file example_double_integrator.c
 * @brief Full-order observer for double integrator (canonical example)
 * @module mini-full-order-observer
 *
 * Double integrator: x1_dot = x2, x2_dot = u
 * A = [0 1; 0 0], B = [0; 1], C = [1 0] (position only)
 *
 * This is the simplest system requiring an observer (velocity not measured).
 * Knowledge: L6 — Canonical system
 */

#include "full_order_observer.h"
#include "observer_gain.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Full-Order Observer: Double Integrator ===\n\n");

    double A_data[] = {0.0, 1.0, 0.0, 0.0};
    double B_data[] = {0.0, 1.0};
    double C_data[] = {1.0, 0.0};

    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    full_observer_set_system(obs, A_data, B_data, C_data);

    /* Observer poles at {-5, -6} */
    Complex poles[2] = {{-5.0, 0.0}, {-6.0, 0.0}};
    Matrix *L = matrix_create(2, 1);
    observer_gain_dual_ackermann(obs->A, obs->C, poles, L);
    full_observer_set_gain(obs, L->data);
    full_observer_compute_error_dynamics(obs);

    printf("Observer error dynamics eigenvalues:\n");
    observer_print_eigenvalues(obs);

    ObserverState *st = observer_state_create(2, 1);
    double x0_hat[] = {0.0, 0.0};
    observer_state_set_initial(st, x0_hat);

    Vector *x_true = vector_create_from_array((double[]){2.0, -1.0}, 2);
    Vector *u = vector_create_constant(1, 0.5);
    Vector *y = vector_create(1);

    printf("\nSimulation with u=0.5, x(0)=[2, -1], x_hat(0)=[0, 0]\n\n");

    double dt = 0.01;
    for (int step = 0; step <= 300; step++) {
        double t = step * dt;

        /* True plant */
        Vector *x_dot = vector_create(2);
        matrix_vector_multiply(obs->A, x_true, x_dot);
        Vector *Bu = vector_create(2);
        matrix_vector_multiply(obs->B, u, Bu);
        vector_add(x_dot, Bu, x_dot);
        for (int i = 0; i < 2; i++) x_true->data[i] += dt * x_dot->data[i];
        vector_free(x_dot); vector_free(Bu);

        matrix_vector_multiply(obs->C, x_true, y);
        observer_step_rk4(obs, st, u, y, dt);

        if (step % 50 == 0) {
            printf("t=%.2f: x=[%7.4f, %7.4f], x_hat=[%7.4f, %7.4f], ||e||=%.6f\n",
                   t, x_true->data[0], x_true->data[1],
                   st->x_hat->data[0], st->x_hat->data[1],
                   observer_error_norm(x_true, st));
        }
    }

    double final_err = observer_error_norm(x_true, st);
    printf("\nFinal error: %.6f\n", final_err);
    printf("Observer convergence rate: %.2f rad/s\n", observer_convergence_rate(obs));

    if (final_err < 0.02)
        printf("\n[PASS] Observer converges to true state!\n");
    else
        printf("\n[INFO] Continue simulation for full convergence.\n");

    full_observer_free(obs); observer_state_free(st);
    vector_free(x_true); vector_free(u); vector_free(y);
    matrix_free(L);
    return 0;
}
