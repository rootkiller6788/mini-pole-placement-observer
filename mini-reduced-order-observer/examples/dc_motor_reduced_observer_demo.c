/**
 * @file dc_motor_reduced_observer_demo.c
 * @brief DC motor velocity estimation using reduced-order observer
 * @module mini-reduced-order-observer
 *
 * Demonstrates a 1st-order reduced observer estimating armature current
 * from speed measurement in a DC motor.
 *
 * System: 2nd-order DC motor
 *   State x = [ω (speed, rad/s); i_a (current, A)]
 *   Input u = V_a (armature voltage, V)
 *   Output y = ω (speed measurement via tachometer)
 *
 * Reduced-order observer order: 1 (n-p = 2-1 = 1)
 *
 * Reference: Ogata, "Modern Control Engineering" (5th Ed), Example 12.5
 *            Franklin, Powell, Emami-Naeini (8th Ed), Chapter 7
 */

#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  DC Motor Reduced-Order Observer Demo\n");
    printf("  Estimating armature current from speed measurement\n");
    printf("============================================================\n\n");

    /* DC Motor Parameters (small brushed motor) */
    double R = 2.0;      /* Armature resistance [Ω] */
    double L_val = 0.5;  /* Armature inductance [H] */
    double Kt = 0.1;     /* Torque constant [N·m/A] */
    double J = 0.02;     /* Rotor inertia [kg·m²] */
    double b = 0.01;     /* Viscous friction [N·m·s] */

    printf("Motor Parameters:\n");
    printf("  R = %.2f Ω, L = %.2f H, Kt = %.2f N·m/A\n", R, L_val, Kt);
    printf("  J = %.3f kg·m², b = %.3f N·m·s\n\n", J, b);

    /* Observer Configuration: Butterworth pole at -8 rad/s */
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_BUTTERWORTH,
        .ts = 0.5,          /* Desired 5% settling time ~ 0.5s */
        .damping = 0.707,
        .alpha = 8.0,       /* ω_c = 8 rad/s */
        .dt = 0.001,        /* 1ms integration step */
        .discrete = false
    };

    ReducedObserver *obs = ro_observer_dc_motor_create(R, L_val, Kt, J, b, &config);
    if (!obs) {
        printf("ERROR: Failed to create observer\n");
        return 1;
    }

    printf("Observer Created:\n");
    ro_observer_print(obs);
    printf("\n");

    /* Simulation */
    double dt = 0.001;
    double t_final = 1.0;
    int steps = (int)(t_final / dt);

    /* Initial conditions */
    double omega_true = 0.0;
    double i_a_true = 0.0;
    double Va = 12.0;  /* 12V step input */

    RO_Vector *u = ro_vector_create_from_array(&Va, 1);
    RO_Vector *y = ro_vector_create(1);
    RO_Vector *x_hat = NULL;

    printf("Simulation: %d steps, dt = %.4f s\n", steps, dt);
    printf("  t[s]      ω_true     ω_hat      i_true     i_hat      e_norm\n");
    printf("  --------  ---------  ---------  ---------  ---------  --------\n");

    int print_interval = steps / 20;
    if (print_interval < 1) print_interval = 1;

    for (int k = 0; k <= steps; k++) {
        double t = k * dt;

        /* True plant dynamics (Euler integration) */
        double domega = -(b/J)*omega_true + (Kt/J)*i_a_true;
        double di_a = -(Kt/L_val)*omega_true - (R/L_val)*i_a_true + Va/L_val;
        omega_true += dt * domega;
        i_a_true += dt * di_a;

        /* Measurement: speed with small noise */
        y->data[0] = omega_true + 0.01 * sin(100.0 * t);

        /* Observer update */
        bool ok = ro_observer_update_continuous(obs, u, y, dt, &x_hat);
        if (!ok) { printf("Observer update failed at t=%.4f\n", t); break; }

        if (k % print_interval == 0 || k == steps) {
            double e_norm = sqrt(pow(x_hat->data[0] - omega_true, 2) +
                                 pow(x_hat->data[1] - i_a_true, 2));
            printf("  %8.4f  %9.4f  %9.4f  %9.4f  %9.4f  %8.6f\n",
                   t, omega_true, x_hat->data[0], i_a_true, x_hat->data[1], e_norm);
        }

        ro_vector_free(x_hat);
        x_hat = NULL;
    }

    printf("\nFinal estimation error norm: ");
    RO_Vector *x_true_v = ro_vector_create_from_array(
        (double[]){omega_true, i_a_true}, 2);
    RO_Vector *e_final = ro_observer_compute_error(obs, x_true_v);
    printf("%.6f\n", ro_vector_norm(e_final));

    /* Complexity comparison */
    double ratio = ro_observer_complexity_ratio(2, 1);
    printf("\nComputational complexity:\n");
    printf("  Full-order observer:  O(%d²) = O(%d) per update\n", 2, 4);
    printf("  Reduced-order:        O(%d²) = O(%d) per update\n", 1, 1);
    printf("  Speedup: %.1fx\n\n", ratio);

    ro_vector_free(u);
    ro_vector_free(y);
    ro_vector_free(x_true_v);
    ro_vector_free(e_final);
    ro_observer_free(obs);

    printf("DC Motor Observer Demo Complete.\n");
    return 0;
}
