# Knowledge Graph — mini-pole-placement-siso

## L1: Definitions (Complete)

| Concept | C Definition | Location |
|---------|-------------|----------|
| SISO state-space system | `siso_system_t` | `include/pole_placement.h` |
| State feedback control law u = -Kx | `state_feedback_t` | `include/pole_placement.h` |
| Pole specification (real/imag) | `pole_spec_t` | `include/pole_placement.h` |
| Placement result | `placement_result_t` | `include/pole_placement.h` |
| Controllability (Kalman rank) | `controllability_t` | `include/pole_placement.h` |
| Observability (dual) | `observability_t` | `include/observer.h` |
| Full-order Luenberger observer | `full_order_observer_t` | `include/observer.h` |
| Reduced-order observer | `reduced_order_observer_t` | `include/observer.h` |
| Observer gain | `observer_gain_t` | `include/observer.h` |
| Observer error dynamics | `observer_error_t` | `include/observer.h` |
| System transformation | `similarity_transform_t` | `include/system_defs.h` |
| Discrete-time system | `discrete_system_t` | `include/system_defs.h` |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Feedback modifies eigenvalues | `ackermann_pole_placement`, `bass_gura_pole_placement` |
| Kalman controllability rank condition | `controllability_matrix`, `is_controllable` |
| Kalman observability (dual) | `observability_matrix`, `is_observable` |
| Separation principle | `verify_separation_principle` |
| Duality: observer = transpose of controller | `dual_observer_gain_via_ackermann` |
| Observer error dynamics | `observer_error_analysis` |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| Companion form (controllable) | `controllable_canonical_transform` |
| Hankel matrix | `hankel_from_polynomial` |
| Matrix polynomial | `matrix_polynomial` |
| Sylvester equation | `sylvester_solve` |
| QR decomposition | `mat_eigen_qr`, `householder_tri` |
| SVD (compact) | `mat_rank`, condition number estimation |
| Block matrix | `block_matrix_t` |
| Canonical forms | `companion_form_t` |

## L4: Fundamental Laws (Complete)

| Theorem | Implementation | Formal Proof (Lean) |
|---------|---------------|---------------------|
| Ackermann formula | `ackermann_pole_placement` | `ackermann_existence` |
| Bass-Gura formula | `bass_gura_pole_placement` | — |
| Kalman duality | `dual_observer_gain_*` | `duality_dimension` |
| Separation principle | `verify_separation_principle` | `separation_principle_structure` |
| Observer error convergence | `observer_convergence_rate` | `observer_error_convergence` |
| DC tracking gain | `dc_feedforward_gain` | `dc_gain_scalar` |

## L5: Computational Methods (Complete)

| Algorithm | Implementation |
|-----------|---------------|
| Faddeev-Leverrier (char poly) | `characteristic_polynomial` |
| Matrix polynomial (Horner) | `matrix_polynomial` |
| Ackermann pole placement | `ackermann_pole_placement` |
| Bass-Gura pole placement | `bass_gura_pole_placement` |
| Dual observer gain (Ackermann) | `dual_observer_gain_via_ackermann` |
| Dual observer gain (Bass-Gura) | `dual_observer_gain_via_bass_gura` |
| Full-order observer update | `full_order_observer_update` |
| Reduced-order observer | `reduced_order_observer_init/update` |
| Discrete-time observer | `discrete_observer_gain` |
| QR eigenvalue (Francis) | `mat_eigen_qr` |
| Hessenberg reduction | `householder_tri` |
| Sylvester solver | `sylvester_solve` |
| Polynomial expansion | `poles_to_polynomial` |

## L6: Canonical Problems (Complete)

| System | Example File |
|--------|-------------|
| Inverted pendulum pole placement | `examples/example_inverted_pendulum.c` |
| DC motor observer control | `examples/example_dc_motor.c` |
| Mass-spring-damper observer | `examples/example_mass_spring.c` |

## L7: Applications (Complete)

| Application | Implementation |
|------------|---------------|
| Observer-based tracking control | `observer_based_control_step` |
| DC motor with observer (industrial) | `examples/example_dc_motor.c` |
| Simulation with observer feedback | `simulate_observer_control` |
| Feedforward tracking design | `dc_feedforward_gain` |

## L8: Advanced Topics (Partial+)

| Topic | Implementation |
|-------|---------------|
| Eigenvalue sensitivity analysis | `eigenvalue_sensitivity` |
| Robust pole placement considerations | Condition number reporting in `placement_result_t` |
| Convergence rate analysis | `observer_convergence_rate` |

## L9: Research Frontiers (Partial)

Documented in this knowledge graph and `course-tree.md`.
Future extensions: nonlinear observer (EKF), H-infinity observer, sliding mode observer.
