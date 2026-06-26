/**
 * @file distillation_column_observer_demo.c
 * @brief Distillation column composition estimation using reduced-order observer
 * @module mini-reduced-order-observer
 *
 * Demonstrates a 1st-order reduced observer estimating bottoms composition
 * from distillate composition measurement in a binary distillation column.
 *
 * System: 2-state simplified binary distillation
 *   State x = [x_D (distillate composition); x_B (bottoms composition)]
 *   Input u = feed composition disturbance
 *   Output y = x_D (measured distillate composition)
 *
 * Reduced-order observer order: 1 (n-p = 2-1 = 1)
 *
 * The reduced-order observer estimates unmeasured bottoms composition
 * which is critical for product quality control but often not directly
 * measurable online.
 *
 * Reference: Skogestad (1997) "Dynamics and Control of Distillation Columns"
 *            Luyben, "Process Modeling, Simulation, and Control" (2nd Ed)
 */

#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  Distillation Column Reduced-Order Observer Demo\n");
    printf("  Estimating bottoms composition from distillate measurement\n");
    printf("============================================================\n\n");

    /* Column Parameters */
    double alpha = 2.5;    /* Relative volatility */
    double F = 100.0;      /* Feed flowrate [kmol/h] */
    double zf = 0.5;       /* Feed composition [mole fraction] */
    double V = 150.0;      /* Vapor boilup [kmol/h] */

    printf("Column Parameters:\n");
    printf("  α = %.1f, F = %.1f kmol/h, z_f = %.2f\n", alpha, F, zf);
    printf("  V = %.1f kmol/h\n\n", V);

    /* Observer Configuration: dominant pole design for slow process */
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_DOMINANT_POLE,
        .ts = 10.0,          /* 5% settling time ~ 10s (slow process) */
        .damping = 0.9,      /* Well-damped for smooth estimate */
        .alpha = 0.4,        /* ω_c = 0.4 rad/s */
        .dt = 0.05,          /* 50ms integration step */
        .discrete = false
    };

    ReducedObserver *obs = ro_observer_distillation_create(alpha, F, zf, V, &config);
    if (!obs) {
        printf("ERROR: Failed to create observer\n");
        return 1;
    }

    printf("Observer Created (reduced order = %d):\n", obs->n_minus_p);
    ro_observer_print(obs);
    printf("\n");

    /* Error dynamics analysis */
    ErrorDynamics *ed = ro_error_dynamics_construct(obs->sys->A22,
                                                     obs->sys->A12, obs->L);
    if (ed) {
        printf("Error Dynamics Analysis:\n");
        ro_error_dynamics_print(ed);
        printf("\n");

        double ts5, ts2;
        ro_error_settling_time(ed->A_err, &ts5, &ts2);
        printf("  Theoretical settling time 5%%: %.2f s\n", ts5);
        printf("  Theoretical settling time 2%%: %.2f s\n\n", ts2);
        ro_error_dynamics_free(ed);
    }

    /* Simulation */
    double dt = 0.05;
    double t_final = 30.0;   /* 30 second simulation */
    int steps = (int)(t_final / dt);

    /* Initial conditions */
    double xD_true = 0.95;   /* Initial distillate purity */
    double xB_true = 0.05;   /* Initial bottoms impurity */
    double u_feed = 0.5;     /* Feed composition (nominal) */

    /* System matrix elements (simplified linearized model) */
    double a11 = -V;         /* Holdup H=1 assumed */
    double a12 = V;
    double a21 = V;
    double a22 = -(V + F);

    RO_Vector *u = ro_vector_create_from_array(&u_feed, 1);
    RO_Vector *y = ro_vector_create(1);
    RO_Vector *x_hat = NULL;

    printf("Simulation: %d steps, dt = %.3f s\n", steps, dt);
    printf("  t[s]      xD_true    xD_hat     xB_true    xB_hat     e_B\n");
    printf("  --------  ---------  ---------  ---------  ---------  ---------\n");

    int print_interval = steps / 25;
    if (print_interval < 1) print_interval = 1;

    for (int k = 0; k <= steps; k++) {
        double t = k * dt;

        /* Step disturbance: feed composition changes at t=5s */
        if (t > 5.0) u_feed = 0.55;  /* ±5% step in feed composition */
        u->data[0] = u_feed * F;

        /* True plant dynamics (Euler integration) */
        double dxD = a11 * xD_true + a12 * xB_true + u->data[0];
        double dxB = a21 * xD_true + a22 * xB_true;
        xD_true += dt * dxD;
        xB_true += dt * dxB;

        /* Clamp to physical range */
        if (xD_true > 1.0) xD_true = 1.0;
        if (xD_true < 0.0) xD_true = 0.0;
        if (xB_true > 1.0) xB_true = 1.0;
        if (xB_true < 0.0) xB_true = 0.0;

        /* Measurement: distillate composition (with noise) */
        y->data[0] = xD_true + 0.005 * sin(50.0 * t);

        /* Observer update */
        bool ok = ro_observer_update_continuous(obs, u, y, dt, &x_hat);
        if (!ok) { printf("Observer update failed at t=%.4f\n", t); break; }

        if (k % print_interval == 0 || k == steps) {
            double e_B = x_hat->data[1] - xB_true;
            printf("  %8.3f  %9.4f  %9.4f  %9.4f  %9.4f  %9.6f\n",
                   t, xD_true, x_hat->data[0], xB_true, x_hat->data[1], e_B);
        }

        ro_vector_free(x_hat);
        x_hat = NULL;
    }

    /* Innovation analysis */
    printf("\nInnovation Analysis:\n");
    RO_Vector *innov = ro_observer_innovation(obs, y);
    if (innov) {
        printf("  Current innovation: %.6f\n", innov->data[0]);
        ro_vector_free(innov);
    }

    /* Final estimation error */
    RO_Vector *x_true = ro_vector_create_from_array(
        (double[]){xD_true, xB_true}, 2);
    RO_Vector *e_final = ro_observer_compute_error(obs, x_true);

    printf("\nFinal Estimation Error: ||e|| = ");
    if (e_final) printf("%.6f\n", ro_vector_norm(e_final));

    /* Operational insight */
    printf("\n============================================================\n");
    printf("  Practical significance:\n");
    printf("  - Bottoms composition analyzers cost $20k-50k\n");
    printf("  - Online analyzers have 5-20 minute dead time\n");
    printf("  - Reduced-order observer: instant estimate from cheap\n");
    printf("    distillate measurement (standard instrumentation)\n");
    printf("  - Enables real-time dual-composition control (Ryskamp's)\n");
    printf("============================================================\n");

    /* Cleanup */
    ro_vector_free(u);
    ro_vector_free(y);
    ro_vector_free(x_true);
    ro_vector_free(e_final);
    ro_observer_free(obs);

    printf("\nDistillation Observer Demo Complete.\n");
    return 0;
}
