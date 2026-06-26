/**
 * @file example_dc_motor_duality.c
 * @brief Duality Applied to DC Motor Observer Design
 *
 * Demonstrates the duality principle on a DC motor model:
 *   - Armature-controlled DC motor with state [θ, ω]
 *   - Controllability analysis
 *   - Observer design via dual pole placement
 *   - Verification that observer poles meet specification
 *
 * DC Motor parameters (canonical): R=1Ω, L=0.5H, Kb=0.01, Kt=0.01, J=0.01, Bm=0.1
 * Continuous-time state-space model:
 *   A = [0   1; 0  -Bm/J - Kt*Kb/(J*R)]
 *   B = [0; Kt/(J*R)]
 *   C = [1  0]  (measure angular position)
 *
 * This example shows how duality converts an observer design problem
 * into a controller design problem on the dual system.
 */
#include "duality_core.h"
#include "duality_controllability_observability.h"
#include "duality_pole_placement.h"
#include "duality_gramian.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Duality in DC Motor Observer Design ===\n\n");

    /* DC Motor Parameters */
    double R  = 1.0;    /* Armature resistance (Ohm) */
    double L  = 0.5;    /* Armature inductance (H) */
    double Kb = 0.01;   /* Back-EMF constant (V·s/rad) */
    double Kt = 0.01;   /* Torque constant (N·m/A) */
    double J  = 0.01;   /* Rotor inertia (kg·m²) */
    double Bm = 0.1;    /* Viscous friction (N·m·s/rad) */

    printf("DC Motor Parameters:\n");
    printf("  R=%.2f Ω, L=%.2f H, Kb=%.3f, Kt=%.3f, J=%.3f, Bm=%.2f\n\n",
           R, L, Kb, Kt, J, Bm);

    /* State-space model: x = [θ (angle), ω (angular velocity)] */
    ss_system_t motor = ss_system_alloc(2, 1, 1);

    /* A matrix */
    motor.A[0] = 0.0;
    motor.A[1] = 1.0;
    motor.A[2] = 0.0;
    motor.A[3] = -(Bm/J + Kt*Kb/(J*R));

    /* B matrix */
    motor.B[0] = 0.0;
    motor.B[1] = Kt/(J*R);

    /* C matrix — measure angular position only */
    motor.C[0] = 1.0;
    motor.C[1] = 0.0;

    printf("Primal System Σ = (A, B, C):\n");
    printf("  A = [%.4f  %.4f; %.4f  %.4f]\n",
           motor.A[0], motor.A[1], motor.A[2], motor.A[3]);
    printf("  B = [%.4f; %.4f]\n", motor.B[0], motor.B[1]);
    printf("  C = [%.4f  %.4f]\n\n", motor.C[0], motor.C[1]);

    /* Check open-loop eigenvalues */
    double eig_r[2], eig_i[2];
    int max_iter = 200;
    eigen_decompose(2, motor.A, eig_r, eig_i, &max_iter, 1e-10);
    printf("Open-loop eigenvalues: %.4f%+.4fj, %.4f%+.4fj\n\n",
           eig_r[0], eig_i[0], eig_r[1], eig_i[1]);

    /* Controllability check */
    controllability_matrix_t cm = controllability_matrix_alloc(2, 1);
    controllability_matrix_compute(&motor, &cm);
    printf("Controllability: rank=%d, det=%.6f, controllable=%s\n",
           cm.rank, cm.det, cm.is_controllable ? "YES" : "NO");

    /* Observability check */
    observability_matrix_t om = observability_matrix_alloc(2, 1);
    observability_matrix_compute(&motor, &om);
    printf("Observability:   rank=%d, observable=%s\n\n",
           om.rank, om.is_observable ? "YES" : "NO");

    /* Build dual system Σ_d = (A^T, C^T, B^T) */
    duality_pair_t dp = duality_pair_alloc(2, 1, 1);
    duality_pair_build(&motor, &dp);
    printf("Dual System Σ_d = (A^T, C^T, B^T):\n");
    printf("  A_d = [%.4f  %.4f; %.4f  %.4f]\n",
           dp.dual.A[0], dp.dual.A[1], dp.dual.A[2], dp.dual.A[3]);
    printf("  B_d = [%.4f; %.4f]  (= C^T)\n",
           dp.dual.B[0], dp.dual.B[1]);
    printf("  C_d = [%.4f  %.4f]  (= B^T)\n\n",
           dp.dual.C[0], dp.dual.C[1]);

    /* Design observer via duality: place poles on dual system */
    pole_spec_t observer_poles = pole_spec_alloc(2);
    pole_spec_from_damping_bandwidth(2, 0.7, 10.0, &observer_poles);
    printf("Desired observer poles: %.4f%+.4fj, %.4f%+.4fj\n",
           observer_poles.real_part[0], observer_poles.imag_part[0],
           observer_poles.real_part[1], observer_poles.imag_part[1]);
    printf("  (ζ=0.7, ω_n=10 rad/s — 3-5× faster than plant dynamics)\n\n");

    /* Observer design via duality */
    duality_based_observer_t dbo = duality_based_observer_alloc(2, 1);
    int ret = duality_based_observer_design(&motor, &observer_poles, &dbo);
    if (ret == 0 && dbo.success) {
        printf("Observer designed via duality:\n");
        printf("  L = [%.4f; %.4f]\n", dbo.L_observer[0], dbo.L_observer[1]);
        printf("  A_obs = A - L C = [%.4f %.4f; %.4f %.4f]\n",
               dbo.A_observer[0], dbo.A_observer[1],
               dbo.A_observer[2], dbo.A_observer[3]);
        printf("  Observer eigenvalues: %.4f%+.4fj, %.4f%+.4fj\n\n",
               dbo.eigenvalues_real[0], dbo.eigenvalues_imag[0],
               dbo.eigenvalues_real[1], dbo.eigenvalues_imag[1]);
    } else {
        printf("WARNING: Observer design did not fully converge.\n\n");
    }

    /* Gramian duality verification */
    gramian_duality_t gd = gramian_duality_alloc(2, 1, 1);
    gramian_duality_verify(&motor, &gd);
    printf("Gramian Duality Verification:\n");
    printf("  W_c(primal) trace=%.6f\n", gd.wc_primal.trace);
    printf("  W_o(primal) trace=%.6f\n", gd.wo_primal.trace);
    printf("  ||W_c(Σ) - W_o(Σ_d)||_F = %.2e\n", gd.wc_primal_wo_dual_diff);
    printf("  ||W_o(Σ) - W_c(Σ_d)||_F = %.2e\n", gd.wo_primal_wc_dual_diff);
    printf("  Duality verified: %s\n\n", gd.duality_verified ? "YES ✓" : "NO");

    /* Hankel singular values for model reduction insight */
    hankel_decomposition_t hd = hankel_decomposition_alloc(2);
    hankel_decomposition_compute(&gd.wc_primal, &gd.wo_primal, &hd);
    printf("Hankel Singular Values:\n");
    printf("  σ₁ = %.6f, σ₂ = %.6f\n", hd.hankel_sv[0], hd.hankel_sv[1]);
    printf("  Hankel norm ||Σ||_H = %.6f\n", hd.hankel_norm);
    printf("  Energy decay σ₂/σ₁ = %.6f\n", hd.hsv_ratio);
    printf("  Suggested reduced order: %d\n\n", hd.reduced_order);

    /* Cleanup */
    controllability_matrix_free(&cm);
    observability_matrix_free(&om);
    duality_pair_free(&dp);
    duality_based_observer_free(&dbo);
    gramian_duality_free(&gd);
    hankel_decomposition_free(&hd);
    pole_spec_free(&observer_poles);
    ss_system_free(&motor);

    printf("=== Example Complete ===\n");
    return 0;
}
