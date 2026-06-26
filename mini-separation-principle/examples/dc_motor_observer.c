/**
 * @file dc_motor_observer.c
 * @brief DC motor control with observer-based output feedback
 * @module mini-separation-principle
 *
 * Classic example (L6): DC motor armature control with speed measurement only.
 * Demonstrates separation principle with controller poles {-10, -12}
 * and observer poles {-30, -36} (3x faster rule).
 *
 * Plant model:
 *   x' = [0  1; 0 -5] x + [0; 100] u
 *   y  = [1  0] x
 *
 * Reference: Ogata, Modern Control Engineering (5th Ed, 2010), Ch. 10
 *            Franklin, Powell & Emami-Naeini, Feedback Control (7th Ed, 2015)
 */

#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor Observer-Based Control ===\n");
    printf("Demonstrating the Separation Principle in action\n\n");

    /* Create 2nd-order DC motor model */
    SeparationCompensator *sc = separation_compensator_create(2, 1, 1);

    /* A = [0  1 ]  (angle, angular velocity)
     *     [0 -5 ]  (time constant 0.2 s) */
    sc->A->data[0] = 0.0;  sc->A->data[1] = 1.0;
    sc->A->data[2] = 0.0;  sc->A->data[3] = -5.0;

    /* B = [0; 100] (input gain) */
    sc->B->data[0] = 0.0;
    sc->B->data[1] = 100.0;

    /* C = [1 0] (measure angle only) */
    sc->C->data[0] = 1.0;
    sc->C->data[1] = 0.0;

    /* Controller poles: {-10, -12} — fast but realistic */
    Complex ctrl_poles[2] = {{-10.0, 0.0}, {-12.0, 0.0}};

    /* Observer poles: {-30, -36} — 3x faster than controller */
    Complex obs_poles[2] = {{-30.0, 0.0}, {-36.0, 0.0}};

    printf("Plant: DC motor (2nd order)\n");
    printf("  A = [0 1; 0 -5], B = [0; 100], C = [1 0]\n\n");

    /* Synthesize compensator */
    int r = separation_synthesize(sc, ctrl_poles, obs_poles);
    if (r != 0) {
        printf("ERROR: Compensator synthesis failed (controllability issue?)\n");
        separation_compensator_free(sc);
        return 1;
    }

    /* Display gains */
    printf("State feedback gain K:\n");
    matrix_print(sc->K, "K");
    printf("Observer gain L:\n");
    matrix_print(sc->L, "L");

    /* Verify separation principle */
    int verified = separation_principle_verify(sc, 1e-4);
    printf("\nSeparation Principle Verification: %s\n", verified ? "PASSED" : "FAILED");

    /* Display eigenvalues */
    EigenResult *er_ctrl = eigen_compute(sc->A_ctrl);
    EigenResult *er_obs = eigen_compute(sc->A_obs);
    EigenResult *er_cl = eigen_compute(sc->A_cl);

    eigen_print(er_ctrl, "Controller eigenvalues (A-BK)");
    eigen_print(er_obs, "Observer eigenvalues (A-LC)");
    eigen_print(er_cl, "Combined 2n eigenvalues (A_cl)");

    /* Compensator realization */
    printf("\nCompensator realization:\n");
    printf("  Ac = A - B*K - L*C (n=%d)\n", sc->n);
    printf("  Bc = L (observer gain)\n");
    printf("  Cc = -K (negative feedback gain)\n");

    /* Check compensator stability */
    int comp_stable = eigen_is_hurwitz(sc->Ac, 1e-6);
    printf("  Compensator stable: %s\n", comp_stable ? "YES" : "NO");

    /* Simulation */
    Vector *x0 = vector_create_from_array((double[]){1.0, 0.0}, 2);
    Vector *xh0 = vector_create_from_array((double[]){0.0, 0.0}, 2);
    int n_steps = 200;
    Vector *t_out = vector_create(n_steps + 1);
    Matrix *x_out = matrix_create(n_steps + 1, 2);
    Matrix *xh_out = matrix_create(n_steps + 1, 2);
    Matrix *y_out = matrix_create(n_steps + 1, 1);
    Matrix *u_out = matrix_create(n_steps + 1, 1);

    separation_simulate(sc, x0, xh0, 2.0, 0.01, t_out, x_out, xh_out, y_out, u_out);

    printf("\nSimulation Results (100 samples of 200):\n");
    printf("%8s %12s %12s %12s %12s %12s\n",
           "Time", "x1 (true)", "x1 (est)", "x2 (true)", "x2 (est)", "Control");
    for (int k = 0; k <= n_steps; k += 20) {
        printf("%8.3f %12.6f %12.6f %12.6f %12.6f %12.6f\n",
               t_out->data[k],
               x_out->data[k * 2], xh_out->data[k * 2],
               x_out->data[k * 2 + 1], xh_out->data[k * 2 + 1],
               u_out->data[k]);
    }

    /* Final state check */
    double final_x1 = x_out->data[n_steps * 2];
    double final_x2 = x_out->data[n_steps * 2 + 1];
    printf("\nFinal state: [%.6f, %.6f]\n", final_x1, final_x2);
    printf("Converged: %s\n",
           (fabs(final_x1) < 0.01 && fabs(final_x2) < 0.01) ? "YES" : "NO");

    /* Compare observer convergence strategies */
    double tau_eq, tau_3x, tau_slow;
    separation_compare_strategies(sc, &tau_eq, &tau_3x, &tau_slow);
    printf("\nConvergence time constants:\n");
    printf("  Equal rate:   tau = %.4f s\n", tau_eq);
    printf("  3x faster:    tau = %.4f s\n", tau_3x);
    printf("  Slow observer: tau = %.4f s\n", tau_slow);

    /* Cleanup */
    eigen_result_free(er_ctrl);
    eigen_result_free(er_obs);
    eigen_result_free(er_cl);
    separation_compensator_free(sc);
    vector_free(x0); vector_free(xh0); vector_free(t_out);
    matrix_free(x_out); matrix_free(xh_out);
    matrix_free(y_out); matrix_free(u_out);

    printf("\n=== DC Motor Example Complete ===\n");
    return 0;
}
