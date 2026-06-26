/**
 * @file ex_inverted_pendulum_observer.c
 * @brief Example: Luenberger observer for inverted pendulum state estimation
 * @module mini-luenberger-observer
 *
 * The inverted pendulum is a classic unstable system requiring full state
 * feedback for stabilization. However, in practice only the pendulum angle θ
 * and cart position x are measured. The angular velocity θ̇ and cart velocity ẋ
 * must be estimated — this is exactly the Luenberger observer's role.
 *
 * This example demonstrates:
 *   1. Observer design for an unstable plant
 *   2. Separation principle: observer + state feedback = stable closed loop
 *   3. Observer convergence despite plant instability
 *   4. Full state estimate quality for feedback control
 *
 * Pendulum parameters (Quanser-style):
 *   M_cart = 0.5 kg,  m_pend = 0.2 kg,  l = 0.3 m
 *   b_fric = 0.1 N·s/m,  g = 9.81 m/s²
 *
 * Observer poles at −8, −10, −12, −14 rad/s
 * (significantly faster than the controller poles at −2, −3, −4, −4.5 rad/s)
 */

#include "observer_applications.h"
#include "luenberger_observer.h"
#include "observer_error_dynamics.h"
#include "observer_gain_design.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Inverted Pendulum Luenberger Observer Example ===\n\n");

    /* Create pendulum observer */
    InvertedPendulumParams params = inverted_pendulum_default_params();
    printf("Pendulum parameters:\n");
    printf("  Cart mass M = %.2f kg, Pendulum mass m = %.3f kg\n", params.M, params.m);
    printf("  Length l = %.2f m, Friction b = %.3f N·s/m\n", params.l, params.b);
    printf("  Gravity g = %.2f m/s²\n\n", params.g);

    LuenbergerObserver *obs = NULL;
    if (inverted_pendulum_observer_create(&params, &obs) != 0 || !obs) {
        printf("Failed to create pendulum observer.\n");
        return 1;
    }

    printf("Observer dimension: n = %d (θ, θ̇, x, ẋ)\n", obs->n);
    printf("Measurements: y₁ = θ (angle), y₂ = x (cart position)\n");
    printf("Input: u = F (force on cart)\n\n");

    /* Design observer */
    if (inverted_pendulum_observer_design(obs, 1.0) != 0) {
        printf("Warning: observer design may have issues.\n");
    }

    /* Display observer gain */
    const double *L = luenberger_get_L(obs);
    printf("Observer gain L (4×2):\n");
    for (int i = 0; i < obs->n; i++) {
        printf("  [");
        for (int j = 0; j < obs->p; j++)
            printf("%10.4f", L[i * obs->p + j]);
        printf(" ]\n");
    }

    /* Error dynamics analysis */
    const double *A_LC = luenberger_get_error_dynamics(obs);
    double *wrk = (double*)malloc((size_t)obs->n * obs->n * sizeof(double));
    double *er = (double*)malloc((size_t)obs->n * sizeof(double));
    double *ei = (double*)malloc((size_t)obs->n * sizeof(double));
    for (int i = 0; i < obs->n * obs->n; i++) wrk[i] = A_LC[i];
    error_dynamics_eigenvalues(wrk, obs->n, er, ei, 1e-10, 500);

    printf("\nError dynamics eigenvalues:\n");
    for (int i = 0; i < obs->n; i++) {
        printf("  λ%d = %8.3f %+8.3fi  ", i+1, er[i], ei[i]);
        double tau = (er[i] != 0) ? -1.0/er[i] : INFINITY;
        printf("(τ = %.3f s)", tau);
        if (er[i] >= 0) printf("  *** UNSTABLE ***");
        printf("\n");
    }
    printf("\n");

    /* Simulation: open-loop from small initial angle */
    double dt = 0.001;
    double t_end = 1.0;
    int n_steps = (int)(t_end / dt);

    /* True state starting slightly off upright */
    double x_true[] = {0.05, 0.0, 0.0, 0.0};  /* 0.05 rad tilt */
    double x0_hat[] = {0.0, 0.0, 0.0, 0.0};   /* observer thinks it's upright */
    luenberger_reset(obs, x0_hat);

    printf("Initial condition: θ(0) = %.3f rad (≈ %.1f°)\n",
           x_true[0], x_true[0] * 180.0 / M_PI);
    printf("Initial estimate:  θ̂(0) = 0, ω̂(0) = 0, x̂(0) = 0, ẋ̂(0) = 0\n\n");

    printf("Time    θ_true    θ_hat     θ_err     ω_true    ω_hat\n");
    printf("----   -------   -------   -------   -------   -------\n");

    for (int k = 0; k <= n_steps; k++) {
        double t = k * dt;

        if (k % (n_steps / 20) == 0 || k == n_steps) {
            printf("%.3f  %8.4f  %8.4f  %8.4f  %8.4f  %8.4f\n",
                   t, x_true[0], obs->x_hat[0],
                   x_true[0] - obs->x_hat[0],
                   x_true[1], obs->x_hat[1]);
        }

        /* Measurements */
        double y[] = {x_true[0], x_true[2]};  /* θ and x */
        double u[] = {0.0};  /* No control input (open loop) */

        /* Observer update */
        luenberger_update(obs, y, u, dt);

        /* Plant dynamics (unstable open-loop) */
        double M = params.M, m = params.m, l = params.l;
        double b = params.b, g = params.g;
        double I = m * l * l / 3.0;
        double den = (M + m) * I + M * m * l * l;

        double dxdt[4];
        dxdt[0] = x_true[1];  /* dθ/dt = θ̇ */
        dxdt[1] = ((M + m) * m * g * l / den) * x_true[0]
                - (m * l * b / den) * x_true[3];
        dxdt[2] = x_true[3];  /* dx/dt = ẋ */
        dxdt[3] = -(m * m * g * l * l / den) * x_true[0]
                - ((I + m * l * l) * b / den) * x_true[3];

        for (int i = 0; i < 4; i++)
            x_true[i] += dt * dxdt[i];
    }

    /* Final error analysis */
    double final_err[4];
    for (int i = 0; i < 4; i++)
        final_err[i] = x_true[i] - obs->x_hat[i];

    printf("\nFinal estimation errors:\n");
    printf("  θ error:  %.6f rad\n", final_err[0]);
    printf("  ω error:  %.6f rad/s\n", final_err[1]);
    printf("  x error:  %.6f m\n", final_err[2]);
    printf("  ẋ error: %.6f m/s\n", final_err[3]);

    /* Compute error trajectory */
    double e0[4] = {0.05, 0.0, 0.0, 0.0};  /* initial error = initial condition */
    ErrorTrajectory *et = error_trajectory_compute(A_LC, e0, 4, 0.0, 1.0, 100);
    if (et) {
        printf("\nError convergence analysis:\n");
        printf("  Peak overshoot: %.4fx initial error\n", et->overshoot);
        printf("  5%% settling time: %.4f s\n", et->five_percent_time);

        double rate;
        double r2 = error_convergence_rate(et, &rate);
        printf("  Exponential rate: %.4f (R² = %.4f)\n", rate, r2);

        error_trajectory_free(et);
    }

    free(wrk); free(er); free(ei);
    luenberger_free(obs);
    printf("\n=== Done ===\n");
    return 0;
}
