/**
 * @file inverted_pendulum_obs.c
 * @brief Inverted pendulum stabilization with observer
 * @module mini-separation-principle
 *
 * Classic control benchmark (L6): Inverted pendulum on a cart.
 * Full state is not measurable — only cart position and pendulum angle
 * are available. Observer estimates cart velocity and angular velocity.
 *
 * Linearized model (upright equilibrium):
 *   States: [x, theta, x_dot, theta_dot]
 *
 * Demonstrates reduced-order observer when partial states are measured.
 *
 * Reference: Ogata, Modern Control Engineering (5th Ed, 2010), Ch. 12
 *            Kwakernaak & Sivan, Linear Optimal Control Systems (1972)
 */

#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Inverted Pendulum: Observer-Based Stabilization ===\n");
    printf("Demonstrating separation principle on a 4th-order system\n\n");

    /* Inverted pendulum parameters */
    double M = 0.5;   /* cart mass (kg) */
    double m = 0.2;   /* pendulum mass (kg) */
    double l = 0.3;   /* pendulum half-length (m) */
    double g = 9.81;  /* gravity (m/s^2) */
    double I = m * l * l / 3.0;  /* moment of inertia */

    double denom = (M + m) * I + M * m * l * l;
    double a22 = -(I + m * l * l) * 0.1 / denom;  /* damping approx */
    double a23 = m * m * g * l * l / denom;
    double a42 = -m * l * 0.1 / denom;
    double a43 = m * g * l * (M + m) / denom;
    double b2 = (I + m * l * l) / denom;
    double b4 = m * l / denom;

    printf("Physical parameters:\n");
    printf("  Cart mass M=%.2f, Pendulum mass m=%.2f, Length l=%.2f\n\n", M, m, l);

    SeparationCompensator *sc = separation_compensator_create(4, 1, 2);

    /* A matrix (linearized about upright equilibrium) */
    sc->A->data[0] = 0.0;  sc->A->data[1] = 0.0;  sc->A->data[2] = 1.0;  sc->A->data[3] = 0.0;
    sc->A->data[4] = 0.0;  sc->A->data[5] = 0.0;  sc->A->data[6] = 0.0;  sc->A->data[7] = 1.0;
    sc->A->data[8] = 0.0;  sc->A->data[9] = a23;  sc->A->data[10]=a22;  sc->A->data[11]=0.0;
    sc->A->data[12]= 0.0;  sc->A->data[13]=a43;  sc->A->data[14]=a42;  sc->A->data[15]=0.0;

    /* B matrix */
    sc->B->data[0] = 0.0; sc->B->data[1] = 0.0;
    sc->B->data[2] = b2;  sc->B->data[3] = b4;

    /* C matrix — measure cart position and pendulum angle */
    sc->C->data[0] = 1.0; sc->C->data[1] = 0.0; sc->C->data[2] = 0.0; sc->C->data[3] = 0.0;
    sc->C->data[4] = 0.0; sc->C->data[5] = 1.0; sc->C->data[6] = 0.0; sc->C->data[7] = 0.0;

    /* Check controllability and observability */
    printf("System properties:\n");
    printf("  Controllable: %s\n", is_controllable(sc->A, sc->B, 1e-6) ? "YES" : "NO");
    printf("  Observable:   %s\n", is_observable(sc->A, sc->C, 1e-6) ? "YES" : "NO");
    printf("  Detectable:   %s\n\n", is_detectable(sc->A, sc->C, 1e-6) ? "YES" : "NO");

    /* Controller poles: fast stabilization */
    Complex ctrl_poles[4] = {
        {-4.0, 0.0}, {-5.0, 0.0}, {-3.0, 2.0}, {-3.0, -2.0}
    };

    /* Observer poles: 4x faster for good transient estimation */
    Complex obs_poles[4] = {
        {-16.0, 0.0}, {-20.0, 0.0}, {-12.0, 8.0}, {-12.0, -8.0}
    };

    printf("Synthesizing compensator...\n");
    int r = separation_synthesize(sc, ctrl_poles, obs_poles);
    if (r != 0) {
        printf("ERROR: Synthesis failed (r=%d)\n", r);
        separation_compensator_free(sc);
        return 1;
    }

    /* Verify separation */
    int verified = separation_principle_verify(sc, 1e-3);
    printf("Separation Principle: %s\n\n", verified ? "VERIFIED" : "FAILED");

    printf("Controller gain K (1x4):\n");
    matrix_print(sc->K, "K");

    printf("Observer gain L (4x2):\n");
    matrix_print(sc->L, "L");

    /* Show eigenvalues */
    EigenResult *er_ctrl = eigen_compute((Matrix *)sc->A_ctrl);
    eigen_print(er_ctrl, "Controller eigenvalues");
    printf("  Dominant time constant: %.4f s\n\n",
           (er_ctrl->n > 0) ? -1.0 / eigen_spectral_abscissa(sc->A_ctrl) : 0.0);

    /* Simulation from initial angle offset */
    Vector *x0 = vector_create_from_array((double[]){0.0, 0.2, 0.0, 0.0}, 4);
    Vector *xh0 = vector_create_from_array((double[]){0.0, 0.0, 0.0, 0.0}, 4);
    int n_steps = 300;
    Vector *t_out = vector_create(n_steps + 1);
    Matrix *x_out = matrix_create(n_steps + 1, 4);
    Matrix *xh_out = matrix_create(n_steps + 1, 4);
    Matrix *y_out = matrix_create(n_steps + 1, 2);
    Matrix *u_out = matrix_create(n_steps + 1, 1);

    separation_simulate(sc, x0, xh0, 3.0, 0.01, t_out, x_out, xh_out, y_out, u_out);

    printf("Simulation: pendulum angle recovery\n");
    printf("  Initial angle: 0.2 rad (11.5 deg)\n");
    printf("Time     Angle(true) Angle(est)  AngVel(true) AngVel(est)  Control\n");
    printf("-------- ----------- ----------- ------------ ------------  --------\n");
    for (int k = 0; k <= n_steps; k += 30) {
        printf("%7.3f  %10.6f %10.6f %12.6f %12.6f %10.4f\n",
               t_out->data[k],
               x_out->data[k * 4 + 1], xh_out->data[k * 4 + 1],
               x_out->data[k * 4 + 3], xh_out->data[k * 4 + 3],
               u_out->data[k]);
    }

    /* Check stabilization */
    double final_angle = fabs(x_out->data[n_steps * 4 + 1]);
    printf("\nFinal pendulum angle: %.6f rad\n", final_angle);
    printf("Stabilized: %s\n", (final_angle < 0.01) ? "YES" : "NO");

    /* Cleanup */
    eigen_result_free(er_ctrl);
    separation_compensator_free(sc);
    vector_free(x0); vector_free(xh0); vector_free(t_out);
    matrix_free(x_out); matrix_free(xh_out);
    matrix_free(y_out); matrix_free(u_out);

    printf("\n=== Inverted Pendulum Example Complete ===\n");
    return 0;
}
