/**
 * @file ex_first_order_observer.c
 * @brief Example: Luenberger observer on first-order system
 * @module mini-luenberger-observer
 *
 * Demonstrates the basic observer cycle on a scalar system:
 *   Plant:   ẋ(t) = −a·x(t) + b·u(t)
 *   Output:  y(t) = c·x(t)
 *   Observer: dx̂/dt = −a·x̂ + b·u + L·(y − c·x̂)
 *
 * The observer error e = x − x̂ follows: ė = −(a + L·c)·e
 * With a > 0 (stable plant), we demonstrate:
 *   1. Observer converges faster than the plant's natural dynamics
 *   2. Observer recovers from initial estimation error
 *   3. Effect of observer gain L on convergence rate
 */

#include "luenberger_observer.h"
#include "observer_error_dynamics.h"
#include "observer_gain_design.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Luenberger Observer: First-Order System Example ===\n\n");

    /* Plant parameters: ẋ = −x + u, y = x */
    double a = 1.0, b = 1.0, c_param = 1.0;

    printf("Plant:  dx/dt = −%.1f·x + %.1f·u\n", a, b);
    printf("Output: y = %.1f·x\n\n", c_param);

    /* Create observer (1 state, 1 input, 1 output) */
    LuenbergerObserver *obs = luenberger_create(1, 1, 1);
    if (!obs) { printf("Failed to create observer.\n"); return 1; }

    double A[] = {-a};
    double B[] = {b};
    double C[] = {c_param};
    luenberger_set_system(obs, A, B, C);

    /* Design observer with pole at −5 (plant pole is at −1) */
    printf("Plant pole:     λ_plant = −%.1f (τ = %.1f s)\n", a, 1.0/a);

    double L_manual[] = {4.0};  /* −(a + L·c) = −5 → L = 4 */
    luenberger_set_L(obs, L_manual);
    printf("Observer gain:  L = %.1f\n", L_manual[0]);
    printf("Observer pole:  λ_obs = −(a + L·c) = %.1f (τ = %.3f s)\n\n",
           a + L_manual[0]*c_param, 1.0/(a + L_manual[0]*c_param));

    /* Simulation parameters */
    double dt = 0.01;
    double t_end = 2.0;
    int n_steps = (int)(t_end / dt);

    /* True state, initial estimate, input */
    double x_true = 2.0;
    double u = 1.0;

    /* Initial estimate: wrong by 2 units */
    luenberger_reset(obs, (double[]){0.0});
    printf("Initial conditions:\n");
    printf("  x(0) = %.2f,  x̂(0) = 0.0,  e(0) = %.2f\n\n", x_true, x_true);

    printf("Time\tx_true\tx_hat\t\terror\n");
    printf("----\t------\t-----\t\t-----\n");

    for (int k = 0; k <= n_steps; k++) {
        double t = k * dt;

        /* Print at intervals */
        if (k % 20 == 0 || k == n_steps) {
            double err = x_true - obs->x_hat[0];
            printf("%.2f\t%.4f\t%.4f\t\t%.4f\n", t, x_true, obs->x_hat[0], err);
        }

        /* Measurement */
        double y = c_param * x_true;

        /* Observer update */
        luenberger_update(obs, &y, &u, dt);

        /* Plant update (Euler integration) */
        x_true += dt * (-a * x_true + b * u);
    }

    /* Final error analysis */
    double final_err = x_true - obs->x_hat[0];
    printf("\nFinal estimation error: %.6f\n", final_err);
    printf("Expected convergence:    error → 0 exponentially\n");

    /* Also compute error dynamics */
    const double *A_LC = luenberger_get_error_dynamics(obs);
    printf("\nError dynamics:  A−LC = %.1f\n", A_LC[0]);
    printf("Error eigenvalue: λ = %.1f\n", A_LC[0]);
    printf("Settling time (2%%):  ≈ %.3f s\n", 4.0 / fabs(A_LC[0]));

    luenberger_free(obs);
    printf("\n=== Done ===\n");
    return 0;
}
