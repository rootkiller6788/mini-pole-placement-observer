# Knowledge Graph: mini-reduced-order-observer

## L1: Definitions

| Item | C Definition | Lean Definition | Status |
|------|-------------|-----------------|--------|
| RO_Matrix | `typedef struct { double *data; int rows, cols; }` | `structure Matrix where ...` | Complete |
| RO_Vector | `typedef struct { double *data; int size; }` | `structure Vector where ...` | Complete |
| ReducedObserver | Core struct with z, L, F, G, H | `structure ReducedObserver where ...` | Complete |
| StatePartition | A11, A12, A21, A22, B1, B2 blocks | `structure StatePartition where ...` | Complete |
| ErrorDynamics | A_err, eigenvalues, convergence metrics | `structure ErrorDynamics where ...` | Complete |
| CoordinateTransform | T, T_inv, A_bar, B_bar, C_bar | Defined in C | Complete |
| ObserverDesignMethod | Enum of 8 design methods | N/A (enum) | Complete |
| ObserverGainResult | L, A_err, achieved poles | Defined in C | Complete |
| ObserverPerformance | ISE, IAE, ITAE, settling times | Defined in C | Complete |
| ROSystem | State-space (A, B, C, D) | `structure LinearSystem where ...` | Complete |
| ReducedObserverConfig | Design parameters struct | Defined in C | Complete |

## L2: Core Concepts

| Concept | Implementation | Status |
|---------|---------------|--------|
| State decomposition | `ro_extract_state_partition()` | Complete |
| Output injection | `ro_observer_update_continuous()` | Complete |
| Innovation form | `observer_derivative()` (dz/dt = Fz + Gu + Hy) | Complete |
| State reconstruction | `ro_reconstruct_full_state()` | Complete |
| Reduced-order estimation | `ro_observer_create()` full pipeline | Complete |
| Observability condition | `ro_is_observable()`, `ro_is_detectable()` | Complete |
| Duality principle | `ro_dual_design_gain()` | Complete |
| Convergence of estimate | `ro_error_convergence_rate()` | Complete |
| Prediction-correction | `ro_observer_update_predict_correct()` | Complete |
| Innovation whiteness test | `ro_innovation_whiteness_test()` | Complete |

## L3: Mathematical Structures

| Structure | Implementation | Status |
|-----------|---------------|--------|
| Similarity transformations | `ro_similarity_transform()` | Complete |
| QR decomposition (MGS) | `qr_decompose_mgs()` in state_transform.c | Complete |
| Basis completion | `ro_find_separation_transform_basis()` | Complete |
| Observer companion form | `ro_to_observer_companion_form()` | Complete |
| Block-observable form | `ro_to_block_observable_form()` | Complete |
| Kronecker product (Lyapunov) | `ro_matrix_lyapunov_solve()` | Complete |
| Sylvester equation | Via Lyapunov solver | Partial |
| Vector spaces (ℝⁿ) | Matrix/Vector operations | Complete |
| Nullspace computation | `ro_find_separation_transform_qr()` | Complete |

## L4: Fundamental Laws & Theorems

| Theorem | Code Verification | Lean Statement | Status |
|---------|------------------|----------------|--------|
| Pole placement for (A22, A12) | `ro_is_observer_pole_placeable()` | Theorem L4.1 | Complete |
| Separation principle | `ro_verify_separation_principle()` | Theorem L4.2 | Complete |
| Observability invariance | `ro_verify_observability_invariance()` | Theorem L4.3 | Complete |
| PBH observability test | `ro_pbh_observability_test()` | Theorem L4.4 | Complete |
| Lyapunov stability | `ro_is_hurwitz()`, `ro_lyapunov_solve()` | Theorem L3.1 | Complete |
| Eigenvalue invariance | `ro_verify_eigenvalue_invariance()` | Documented | Complete |
| Error exponential convergence | `ro_error_convergence_rate()` | Theorem L2.1 | Complete |
| Kalman rank condition | `ro_is_observable()` | Documented | Complete |
| Small-gain robustness | `ro_robust_stability_test()` | Documented | Partial |

## L5: Computational Methods

| Algorithm | Implementation | Status |
|-----------|---------------|--------|
| Ackermann formula (dual) | `ro_acker_gain()` | Complete |
| Bass-Gura method | `ro_bass_gura_gain()` | Complete |
| LQR-based (Riccati) | `ro_lqr_observer_gain()`, `ro_solve_observer_riccati()` | Complete |
| Butterworth pole placement | `ro_butterworth_poles()` | Complete |
| ITAE optimal poles | `ro_itae_poles()` | Complete |
| Dominant pole placement | `ro_dominant_poles()` | Complete |
| Euler integration (cont-time) | `ro_observer_update_continuous()` | Complete |
| RK4 integration | `ro_observer_update_rk4()` | Complete |
| Discrete-time update | `ro_observer_update_discrete()` | Complete |
| Eigenvalue computation (QR) | `ro_matrix_eigenvalues()` | Complete |
| Lyapunov equation solver | `ro_lyapunov_solve()`, `ro_matrix_lyapunov_solve()` | Complete |
| Error simulation | `ro_error_simulate()` | Complete |
| Performance metrics | `ro_compute_performance()` | Complete |
| s↔z plane mapping (Tustin) | `ro_s_to_z_poles()`, `ro_z_to_s_poles()` | Complete |

## L6: Canonical Systems

| System | Implementation | Example | Status |
|--------|---------------|---------|--------|
| DC motor | `ro_observer_dc_motor_create()` | dc_motor_reduced_observer_demo.c | Complete |
| Inverted pendulum | `ro_observer_inverted_pendulum_create()` | inverted_pendulum_reduced_observer_demo.c | Complete |
| Mass-spring-damper | `ro_observer_msd_create()` | test_reduced_observer.c | Complete |
| Distillation column | `ro_observer_distillation_create()` | distillation_column_observer_demo.c | Complete |
| Aircraft pitch dynamics | `ro_observer_aircraft_pitch_create()` | test_reduced_observer.c | Complete |
| DC-DC boost converter | `ro_observer_boost_converter_create()` | test_reduced_observer.c | Complete |

## L7: Applications

| Application | File | Status |
|-------------|------|--------|
| Motor control with tachometer | dc_motor_reduced_observer_demo.c | Complete |
| Aircraft pitch rate estimation | ro_observer_aircraft_pitch_create() | Complete |
| Chemical process composition | distillation_column_observer_demo.c | Complete |
| Power electronics (boost) | ro_observer_boost_converter_create() | Complete |

## L8: Advanced Topics

| Topic | Implementation | Status |
|-------|---------------|--------|
| Minimum-norm gain | `ro_minimum_norm_gain()` | Complete |
| Robust pole region | `ro_robust_gain_region()` | Complete |
| H∞ error norm | `ro_error_hinf_norm()` | Complete |
| Worst-case convergence | `ro_worst_case_convergence()` | Complete |
| Time-varying observers | Lean L8.1 (documented) | Partial |
| Prediction-correction (discrete) | `ro_observer_update_predict_correct()` | Complete |

## L9: Research Frontiers

| Topic | Documentation | Status |
|-------|--------------|--------|
| Event-triggered observers | Lean Research Note L9.1 | Partial |
| Distributed observers | Documented in README | Partial |
| Learning-based gain tuning | Documented in README | Partial |
