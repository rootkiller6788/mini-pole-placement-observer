/**
 * @file inverted_pendulum_reduced_observer_demo.c
 * @brief Inverted pendulum velocity estimation using reduced-order observer
 * @module mini-reduced-order-observer
 *
 * Demonstrates a 2nd-order reduced observer estimating cart and pendulum
 * velocities from position/angle measurements.
 *
 * System: 4th-order linearized inverted pendulum on cart
 *   State x = [x_cart; θ; ẋ_cart; θ̇]
 *   Input u = F (force on cart, N)
 *   Output y = [x_cart; θ] (cart position and pendulum angle)
 *
 * Reduced-order observer order: 2 (n-p = 4-2 = 2)
 * Estimates both velocities from position measurements.
 *
 * Reference: Ogata (5th Ed), Example 12.6
 *            Feedback Instruments pendulum manual
 */

#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  Inverted Pendulum Reduced-Order Observer Demo\n");
    printf("  Estimating velocities from position measurements\n");
    printf("============================================================\n\n");

    /* Inverted Pendulum Parameters */
    double M = 0.5;     /* Cart mass [kg] */
    double m = 0.2;     /* Pendulum mass [kg] */
    double l = 0.3;     /* Pendulum length [m] */
    double g = 9.81;    /* Gravity [m/s²] */

    printf("Pendulum Parameters:\n");
    printf("  M = %.2f kg, m = %.2f kg, l = %.2f m, g = %.2f m/s²\n\n",
           M, m, l, g);

    /* Observer Configuration: ITAE poles for smooth response */
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_ITAE,
        .ts = 0.3,          /* 5% settling time ~ 0.3s */
        .damping = 0.8,
        .alpha = 13.3,      /* ω_n ≈ 13.3 rad/s */
        .dt = 0.0005,        /* 0.5ms integration step */
        .discrete = false
    };

    ReducedObserver *obs = ro_observer_inverted_pendulum_create(M, m, l, g, &config);
    if (!obs) {
        printf("ERROR: Failed to create observer\n");
        return 1;
    }

    printf("Observer Created (reduced order = %d):\n", obs->n_minus_p);
    ro_observer_print(obs);
    printf("\n");

    /* Compute observer bandwidth */
    double bw = ro_observer_bandwidth(obs);
    printf("Observer bandwidth: %.2f rad/s (%.2f Hz)\n\n", bw, bw / (2*M_PI));

    /* Simulation */
    double dt = 0.0005;
    double t_final = 0.5;
    int steps = (int)(t_final / dt);

    /* Initial conditions */
    double x_cart = 0.1;     /* Initial cart displacement 0.1m */
    double theta = 0.05;     /* Initial pendulum angle 0.05 rad */
    double dx = 0.0;
    double dtheta = 0.0;
    double F = 1.0;           /* 1N step force on cart */

    RO_Vector *u = ro_vector_create_from_array(&F, 1);
    RO_Vector *y = ro_vector_create(2);
    RO_Vector *x_hat = NULL;

    /* System matrices for simulation */
    double Mt = M + m;
    double denom = l * (4.0/3.0 * Mt - m);
    double A32 = -m*g/Mt;
    double A42 = Mt*g/(Mt*l);

    printf("Simulation: %d steps, dt = %.5f s\n", steps, dt);
    printf("  t[s]      θ_true     θ_hat      dθ_true    dθ_hat     e_θ_dot\n");
    printf("  --------  ---------  ---------  ---------  ---------  ---------\n");

    int print_interval = steps / 20;
    if (print_interval < 1) print_interval = 1;

    for (int k = 0; k <= steps; k++) {
        double t = k * dt;

        /* True plant dynamics (Euler integration) */
        double ddx = A32 * theta + F/Mt;
        double ddtheta = A42 * theta - F/(Mt*l);
        x_cart += dt * dx;
        theta += dt * dtheta;
        dx += dt * ddx;
        dtheta += dt * ddtheta;

        /* Measurements: positions (noisy) */
        y->data[0] = x_cart + 0.002 * sin(200.0 * t);
        y->data[1] = theta + 0.001 * sin(150.0 * t);

        /* Observer update */
        bool ok = ro_observer_update_continuous(obs, u, y, dt, &x_hat);
        if (!ok) { printf("Observer update failed at t=%.4f\n", t); break; }

        if (k % print_interval == 0 || k == steps) {
            /* Error in pendulum angular velocity estimate */
            double e_dtheta = x_hat->data[3] - dtheta;
            printf("  %8.4f  %9.4f  %9.4f  %9.4f  %9.4f  %9.6f\n",
                   t, theta, x_hat->data[1], dtheta, x_hat->data[3], e_dtheta);
        }

        ro_vector_free(x_hat);
        x_hat = NULL;
    }

    /* Final estimation error */
    RO_Vector *x_true = ro_vector_create_from_array(
        (double[]){x_cart, theta, dx, dtheta}, 4);
    RO_Vector *e_final = ro_observer_compute_error(obs, x_true);

    printf("\nFinal Estimation Error:\n");
    printf("  Cart position error:      ");
    if (e_final) printf("%.6f m\n", e_final->data[0]);
    printf("  Pendulum angle error:     ");
    if (e_final) printf("%.6f rad\n", e_final->data[1]);
    printf("  Cart velocity error:      ");
    if (e_final) printf("%.6f m/s\n", e_final->data[2]);
    printf("  Pendulum ang. vel. error: ");
    if (e_final) printf("%.6f rad/s\n", e_final->data[3]);

    /* Complexity analysis */
    double ratio = ro_observer_complexity_ratio(4, 2);
    printf("\nComputational complexity:\n");
    printf("  Full-order observer:  O(%d²) = O(%d) per update\n", 4, 16);
    printf("  Reduced-order:        O(%d²) = O(%d) per update\n", 2, 4);
    printf("  Speedup: %.1fx\n", ratio);

    ro_vector_free(u);
    ro_vector_free(y);
    ro_vector_free(x_true);
    ro_vector_free(e_final);
    ro_observer_free(obs);

    printf("\nInverted Pendulum Observer Demo Complete.\n");
    return 0;
}
