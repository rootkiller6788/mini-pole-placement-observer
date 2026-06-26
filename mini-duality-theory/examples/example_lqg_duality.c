/**
 * @file example_lqg_duality.c
 * @brief LQG Duality: LQR ↔ Kalman Filter Verification
 *
 * Demonstrates the algebraic equivalence between LQR (optimal control)
 * and Kalman filter (optimal estimation) under the duality map:
 *
 *   P_lqr(A, B, Q, R) = S_kf(A^T, C^T, Q, R)
 *
 * This example constructs matching LQR and Kalman problems and
 * verifies that their Riccati solutions coincide under duality.
 *
 * This is the foundation of the Separation Principle and the LQG
 * controller architecture used in aerospace GNC (Apollo, Space Shuttle,
 * Boeing 747 autopilot).
 */
#include "duality_core.h"
#include "duality_lqg.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== LQG Duality: LQR ↔ Kalman Filter ===\n\n");
    printf("This example verifies the fundamental duality:\n");
    printf("  P_lqr(A, B, Q, R) = S_kf(A^T, C^T, Q, R)\n");
    printf("  K_lqr^T = L_kf\n\n");

    /* System: simple mechanical oscillator (mass-spring-damper) */
    int n = 2, m = 1, p = 1;

    /* A = [0 1; -k/m -c/m] with k=10, c=0.5, m=1 (underdamped) */
    double A_data[4] = {0.0, 1.0, -10.0, -0.5};
    double B_data[2] = {0.0, 1.0};
    double C_data[2] = {1.0, 0.0};

    ss_system_t sys = ss_system_alloc(n, m, p);
    mat_copy(n, n, A_data, sys.A);
    mat_copy(n, m, B_data, sys.B);
    mat_copy(p, n, C_data, sys.C);

    printf("Primal System (Mass-Spring-Damper):\n");
    printf("  A = [%.2f %.2f; %.2f %.2f]\n",
           sys.A[0], sys.A[1], sys.A[2], sys.A[3]);
    printf("  B = [%.2f; %.2f]\n", sys.B[0], sys.B[1]);
    printf("  C = [%.2f %.2f]\n\n", sys.C[0], sys.C[1]);

    /* --- LQR Design --- */
    lqr_problem_t lqr_p = lqr_problem_alloc(n, m);
    mat_copy(n, n, sys.A, lqr_p.A);
    mat_copy(n, m, sys.B, lqr_p.B);
    /* Q = diag(100, 1) — heavily penalize position error */
    lqr_p.Q[0] = 100.0; lqr_p.Q[3] = 1.0;
    lqr_p.R[0] = 0.1;   /* Moderate control effort cost */

    lqr_solution_t lqr_s = lqr_solution_alloc(n, m);
    int ret_lqr = lqr_solve(&lqr_p, &lqr_s);

    if (ret_lqr == 0 && lqr_s.solved) {
        printf("LQR Solution:\n");
        printf("  P (ARE solution) = [%.6f %.6f; %.6f %.6f]\n",
               lqr_s.P[0], lqr_s.P[1], lqr_s.P[2], lqr_s.P[3]);
        printf("  K_lqr = [%.6f %.6f]\n", lqr_s.K_lqr[0], lqr_s.K_lqr[1]);
        printf("  Closed-loop poles: %.4f%+.4fj, %.4f%+.4fj\n",
               lqr_s.eig_cl_real[0], lqr_s.eig_cl_imag[0],
               lqr_s.eig_cl_real[1], lqr_s.eig_cl_imag[1]);
        printf("  ARE residual: %.2e\n", lqr_s.are_residual);
        printf("  LQR guarantees: gain margin ≥ %.1f dB, phase margin ≥ %.1f°\n\n",
               lqr_s.gain_margin, lqr_s.phase_margin);
    }

    /* --- Kalman Filter Design (on dual system) --- */
    kalman_filter_problem_t kf_p = kalman_filter_problem_alloc(n, m);
    /* Dual system: A_d = A^T, C_d = B^T */
    mat_transpose(n, n, sys.A, kf_p.A);
    mat_transpose(n, m, sys.B, kf_p.C);
    /* Use same Q → W and R → V */
    kf_p.W[0] = 100.0; kf_p.W[3] = 1.0;  /* W = Q */
    kf_p.V[0] = 0.1;                      /* V = R */

    kalman_filter_solution_t kf_s = kalman_filter_solution_alloc(n, m);
    int ret_kf = kalman_filter_solve(&kf_p, &kf_s);

    if (ret_kf == 0 && kf_s.solved) {
        printf("Kalman Filter (on dual system) Solution:\n");
        printf("  S (FARE solution) = [%.6f %.6f; %.6f %.6f]\n",
               kf_s.S[0], kf_s.S[1], kf_s.S[2], kf_s.S[3]);
        printf("  L_kf = [%.6f; %.6f]\n", kf_s.L_kf[0], kf_s.L_kf[1]);
        printf("  Observer poles: %.4f%+.4fj, %.4f%+.4fj\n",
               kf_s.eig_obs_real[0], kf_s.eig_obs_imag[0],
               kf_s.eig_obs_real[1], kf_s.eig_obs_imag[1]);
        printf("  FARE residual: %.2e\n", kf_s.are_residual);
        printf("  trace(S) = %.6f (steady-state MSE)\n\n", kf_s.trace_S);
    }

    /* --- Duality Verification --- */
    printf("=== Duality Verification ===\n");
    if (lqr_s.solved && kf_s.solved) {
        double p_diff = 0.0;
        for (int i = 0; i < n * n; i++) {
            double d = lqr_s.P[i] - kf_s.S[i];
            p_diff += d * d;
        }
        p_diff = sqrt(p_diff);
        printf("  ||P_lqr - S_kf||_F = %.6e\n", p_diff);

        double k_lt_diff = 0.0;
        for (int i = 0; i < n * m; i++) {
            double d = lqr_s.K_lqr[i] - kf_s.L_kf[i];
            k_lt_diff += d * d;
        }
        k_lt_diff = sqrt(k_lt_diff);
        printf("  ||K_lqr - L_kf||_F = %.6e\n", k_lt_diff);

        if (p_diff < 1e-4 && k_lt_diff < 1e-4) {
            printf("  → Duality VERIFIED ✓\n");
            printf("  P_lqr = S_kf and K_lqr = L_kf under Φ\n");
        } else {
            printf("  → Duality gap detected — check ARE convergence\n");
        }
    }

    /* --- Separation Principle --- */
    printf("\n=== Separation Principle ===\n");
    separation_principle_t sp = separation_principle_alloc(n, m, p);
    separation_principle_verify(&lqr_s, &kf_s, &sp);
    printf("  LQG closed-loop stable: %s\n", sp.is_stable ? "YES" : "NO");
    printf("  Separation holds: %s\n", sp.separation_holds ? "YES" : "NO");

    /* --- LQG/LTR Analysis --- */
    printf("\n=== LQG/LTR Recovery Analysis ===\n");
    lqg_ltr_result_t ltr = lqg_ltr_result_alloc(n, m, p, 10);
    lqg_ltr_analysis(&lqr_s, &kf_s, &sys, 1.0, &ltr);
    printf("  Recovery gap: %.6e\n", ltr.recovery_gap);
    printf("  Recovery factor: %.2f\n", ltr.recovery_factor);
    printf("  Recovered: %s\n", ltr.recovered ? "YES" : "NO (increase ρ)");

    /* Cleanup */
    ss_system_free(&sys);
    lqr_problem_free(&lqr_p);
    lqr_solution_free(&lqr_s);
    kalman_filter_problem_free(&kf_p);
    kalman_filter_solution_free(&kf_s);
    separation_principle_free(&sp);
    lqg_ltr_result_free(&ltr);

    printf("\n=== Example Complete ===\n");
    return 0;
}
