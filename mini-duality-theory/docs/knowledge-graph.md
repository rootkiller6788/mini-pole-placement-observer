# Knowledge Graph — Duality Theory

## L1: Definitions (Complete ✅)
| Entry | C Struct | Location |
|-------|----------|----------|
| State-space system Σ = (A,B,C,D) | `ss_system_t` | `include/duality_core.h` |
| Duality pair (Σ, Σ_d) | `duality_pair_t` | `include/duality_core.h` |
| Duality map Φ(Σ) = Σ_d | `duality_map_t` | `include/duality_core.h` |
| Controller-observer dual pair | `controller_observer_dual_t` | `include/duality_core.h` |
| LQG dual pair | `lqg_dual_pair_t` | `include/duality_core.h` |
| Adjoint operator | `adjoint_operator_t` | `include/duality_core.h` |
| Quadratic form | `quadratic_form_t` | `include/duality_core.h` |
| Controllability matrix | `controllability_matrix_t` | `include/duality_controllability_observability.h` |
| Observability matrix | `observability_matrix_t` | `include/duality_controllability_observability.h` |
| PBH test result | `pbh_test_t` | `include/duality_controllability_observability.h` |
| Kalman duality result | `kalman_duality_result_t` | `include/duality_controllability_observability.h` |
| Controllability Gramian | `controllability_gramian_t` | `include/duality_gramian.h` |
| Observability Gramian | `observability_gramian_t` | `include/duality_gramian.h` |
| Lyapunov equation | `lyapunov_eqn_t` | `include/duality_gramian.h` |
| LQR problem | `lqr_problem_t` | `include/duality_lqg.h` |
| Kalman filter problem | `kalman_filter_problem_t` | `include/duality_lqg.h` |
| Algebraic Riccati Equation | `algebraic_riccati_eqn_t` | `include/duality_lqg.h` |
| Pole specification | `pole_spec_t` | `include/duality_pole_placement.h` |

**Total: 18 independent struct definitions** (well above ≥5 minimum)

## L2: Core Concepts (Complete ✅)
| Concept | Implementation | Location |
|---------|---------------|----------|
| Duality map Φ application | `duality_map_apply()` | `src/duality_core.c` |
| Involution property Φ∘Φ = I | verified in `duality_map_apply()` | `src/duality_core.c` |
| Controller-observer duality | `controller_observer_dual_verify()` | `src/duality_core.c` |
| Kalman rank condition | `controllability_matrix_compute()` | `src/duality_controllability_observability.c` |
| Observability rank condition | `observability_matrix_compute()` | `src/duality_controllability_observability.c` |
| PBH test duality | `pbh_test_compute()` | `src/duality_controllability_observability.c` |
| Gramian duality W_c(A,B)=W_o(A^T,B^T) | `gramian_duality_verify()` | `src/duality_gramian.c` |
| Certainty equivalence (LQG duality) | `lqg_duality_verify()` | `src/duality_lqg.c` |
| Separation principle | `separation_principle_verify()` | `src/duality_lqg.c` |
| Duality-based observer design | `duality_based_observer_design()` | `src/duality_pole_placement.c` |

## L3: Mathematical Structures (Complete ✅)
| Structure | Implementation | Location |
|-----------|---------------|----------|
| Hilbert space adjoint | `adjoint_operator_verify()` | `src/duality_core.c` |
| Quadratic form analysis | `quadratic_form_analyze()` | `src/duality_core.c` |
| Matrix algebra (mul, transpose, inv) | `mat_mult, mat_transpose, mat_inverse` | `src/matrix_utils.c` |
| Eigenvalue decomposition | `eigen_decompose()` | `src/matrix_utils.c` |
| Schur decomposition | `schur_decompose()` | `src/matrix_utils.c` |
| Kronecker product (implicit in Lyapunov) | `lyapunov_solve_ct()` | `src/matrix_utils.c` |

## L4: Fundamental Laws (Complete ✅)
| Theorem | Verification | Location |
|---------|-------------|----------|
| Kalman Duality Theorem | C/O duality in `src/duality_controllability_observability.c` | Kalman (1960) |
| PBH (Hautus) Lemma | `pbh_test_compute()` | Hautus (1969) |
| Lyapunov equation solvability | `is_hurwitz()` check before Gramian compute | Lyapunov (1892) |
| LQR/Kalman duality | `lqg_duality_verify()` P==S exact match | Kalman (1960) |
| Separation principle | `separation_principle_verify()` | Wonham (1968) |
| Involution of Φ | `duality_map_apply()` Φ∘Φ=I | Kalman (1960) |
| Gramian definiteness ⇔ controllability | `controllability_gramian_compute()` det>0 ⇔ controllable | Kailath (1980) |

## L5: Computational Methods (Complete ✅)
| Algorithm | Implementation | Location |
|-----------|---------------|----------|
| Ackermann formula | `ackermann_formula()` | `src/duality_pole_placement.c` |
| Bass-Gura formula | `bass_gura_formula()` | `src/duality_pole_placement.c` |
| Duality-based observer design | `duality_based_observer_design()` | `src/duality_pole_placement.c` |
| Controllability matrix construction | `controllability_matrix_compute()` | `src/duality_controllability_observability.c` |
| Bartels-Stewart (Lyapunov) | `bartels_stewart_solve()` | `src/duality_gramian.c` |
| Balanced realization | `balanced_realization_compute()` | `src/duality_gramian.c` |
| Hankel SVD | `hankel_decomposition_compute()` | `src/duality_gramian.c` |
| ARE via Newton | `are_solve_newton()` | `src/duality_lqg.c` |
| LQR gain computation | `lqr_solve()` | `src/duality_lqg.c` |
| Kalman gain computation | `kalman_filter_solve()` | `src/duality_lqg.c` |
| QR algorithm (eigenvalues) | `eigen_decompose()` | `src/matrix_utils.c` |
| LU decomposition (linear solve) | `linear_solve()` | `src/matrix_utils.c` |
| Leverrier's algorithm (char poly) | `char_poly_leverrier()` | `src/matrix_utils.c` |
| Matrix exponential (Pade) | `matrix_exponential()` | `src/matrix_utils.c` |

## L6: Canonical Systems (Complete ✅)
| System | Example | Location |
|--------|---------|----------|
| DC Motor | Observer design via duality | `examples/example_dc_motor_duality.c` |
| Mass-Spring-Damper | LQG duality verification | `examples/example_lqg_duality.c` |
| Coupled oscillators | Balanced realization | `examples/example_balanced_realization.c` |

## L7: Applications (Partial ⚠️)
| Application | Evidence | Location |
|-------------|----------|----------|
| Aerospace GNC | LQG duality (Apollo, Boeing 747) | `examples/example_lqg_duality.c` |
| Model reduction (NASA, F-35, SpaceX) | Balanced realization | `examples/example_balanced_realization.c` |
| DC motor control | Observer design | `examples/example_dc_motor_duality.c` |

## L8: Advanced Topics (Partial ⚠️)
| Topic | Status | Location |
|-------|--------|----------|
| LQG/LTR recovery | Implemented | `src/duality_lqg.c` |
| Balanced truncation | Implemented | `src/duality_gramian.c` |
| Output controllability | Defined | `include/duality_controllability_observability.h` |
| Discrete-time Gramians | Implemented | `src/duality_gramian.c` |
| Hankel norm model reduction | Implemented | `src/duality_gramian.c` |

## L9: Research Frontiers (Partial ⚠️)
| Topic | Status |
|-------|--------|
| H∞ duality | Documented only |
| Nonlinear observer duality | Documented only |
| Quantum control duality | Documented only |
