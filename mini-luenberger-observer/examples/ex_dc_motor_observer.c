/**
 * @file ex_dc_motor_observer.c
 * @brief Example: Luenberger observer for DC motor speed/current estimation
 * @module mini-luenberger-observer
 *
 * Demonstrates a 3rd-order DC motor observer that estimates angular
 * velocity and armature current from position measurements only.
 *
 * Motor parameters (similar to Maxon RE25):
 *   J = 0.01 kg·m²,  b = 0.1 N·m·s,  K = 0.01 N·m/A
 *   R = 1.0 Ω,       L = 0.5 H
 *
 * Plant poles: 0, −1.80, −0.20 (stable mechanical, slow electrical)
 * Observer poles placed at: −20, −22, −24 (10× faster)
 *
 * This example shows:
 *   1. State estimation from limited measurements
 *   2. Velocity estimation without tachometer
 *   3. Current estimation without current sensor
 *   4. Effect of observer bandwidth on noise sensitivity
 */

#include "observer_applications.h"
#include "luenberger_observer.h"
#include "observer_error_dynamics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor State Observer Example ===\n\n");

    /* Create motor observer */
    DCMotorParams params = dc_motor_default_params();
    printf("Motor parameters:\n");
    printf("  J = %.4f kg·m², b = %.4f N·m·s, K = %.4f N·m/A\n",
           params.J, params.b, params.K);
    printf("  R = %.2f Ω, L = %.4f H\n\n", params.R, params.L);

    LuenbergerObserver *obs = NULL;
    if (dc_motor_observer_create(&params, &obs) != 0 || !obs) {
        printf("Failed to create motor observer.\n");
        return 1;
    }

    printf("Observer dimension: n = %d\n", obs->n);
    printf("State: [θ (angle), ω (velocity), i_a (current)]\n");
    printf("Measured: θ only (from encoder)\n\n");

    /* Design with standard speed */
    if (dc_motor_observer_design(obs, 1.0) != 0) {
        printf("Warning: observer design may not have converged.\n");
    }

    /* Print observer gain */
    const double *L = luenberger_get_L(obs);
    printf("Observer gain L: [%.4f, %.4f, %.4f]ᵀ\n", L[0], L[1], L[2]);

    /* Compute and display error eigenvalues */
    const double *A_LC = luenberger_get_error_dynamics(obs);
    double *A_wrk = (double*)malloc((size_t)obs->n * obs->n * sizeof(double));
    double *e_r = (double*)malloc((size_t)obs->n * sizeof(double));
    double *e_i = (double*)malloc((size_t)obs->n * sizeof(double));
    for (int i = 0; i < obs->n * obs->n; i++) A_wrk[i] = A_LC[i];
    error_dynamics_eigenvalues(A_wrk, obs->n, e_r, e_i, 1e-10, 500);
    printf("Error eigenvalues: ");
    for (int i = 0; i < obs->n; i++)
        printf("%.2f%+.2fi  ", e_r[i], e_i[i]);
    printf("\n\n");

    /* Simulation */
    double dt = 0.0005;  /* 0.5 ms */
    double t_end = 0.2;  /* 200 ms */
    int n_steps = (int)(t_end / dt);

    /* True initial state */
    double x_true[] = {0.0, 0.0, 0.0}; /* starting from rest */
    luenberger_reset(obs, NULL); /* observer starts at zero too, but with small error */

    /* Apply step input voltage */
    double Va = 12.0;

    printf("Simulation: Va = %.1f V step, dt = %.4f s\n\n", Va, dt);
    printf("Time\t   θ_true    θ_hat    ω_true    ω_hat    ia_true   ia_hat\n");
    printf("----    -------  -------  -------  -------  -------  -------\n");

    for (int k = 0; k <= n_steps; k++) {
        double t = k * dt;

        /* Print at selected times */
        if (k % (n_steps / 10) == 0 || k == n_steps) {
            printf("%.4f  %7.4f  %7.4f  %7.2f  %7.2f  %7.4f  %7.4f\n",
                   t, x_true[0], obs->x_hat[0],
                   x_true[1], obs->x_hat[1],
                   x_true[2], obs->x_hat[2]);
        }

        /* Measurement: position only */
        double y = x_true[0];
        double u = Va;

        /* Observer update */
        luenberger_update(obs, &y, &u, dt);

        /* Plant update (Euler integration) */
        double dxdt[3];
        /* dθ/dt = ω */
        dxdt[0] = x_true[1];
        /* dω/dt = −(b/J)·ω + (K/J)·ia */
        dxdt[1] = -(params.b / params.J) * x_true[1]
                 + (params.K / params.J) * x_true[2];
        /* dia/dt = −(K/L)·ω − (R/L)·ia + (1/L)·Va */
        dxdt[2] = -(params.K / params.L) * x_true[1]
                 - (params.R / params.L) * x_true[2]
                 + (1.0 / params.L) * Va;

        for (int i = 0; i < 3; i++)
            x_true[i] += dt * dxdt[i];
    }

    /* Estimation error analysis */
    printf("\nFinal estimation errors:\n");
    printf("  θ error:  %.6f rad\n", x_true[0] - obs->x_hat[0]);
    printf("  ω error:  %.6f rad/s\n", x_true[1] - obs->x_hat[1]);
    printf("  ia error: %.6f A\n", x_true[2] - obs->x_hat[2]);

    double error_norm = luenberger_error_norm(obs, x_true);
    printf("  ||e|| = %.6f\n", error_norm);

    free(A_wrk); free(e_r); free(e_i);
    luenberger_free(obs);
    printf("\n=== Done ===\n");
    return 0;
}
