# Knowledge Graph — mini-full-order-observer

## L1: Definitions — Complete

| # | Concept | C Type | Lean Definition |
|---|---------|--------|-----------------|
| 1 | Matrix (dense, row-major) | `Matrix {rows, cols, data, owns_data}` | `structure Matrix (n m : Nat)` |
| 2 | Vector | `Vector {size, data, owns_data}` | — (via Matrix) |
| 3 | Complex number | `Complex {real, imag}` | — |
| 4 | Linear system (A, B, C) | `LinearSystem {A, B, C, n, m, p}` | `structure StateSpaceSystem` |
| 5 | Full-order observer | `FullOrderObserver {A, B, C, L, A_obs}` | `structure FullOrderObserverLean` |
| 6 | Observer state | `ObserverState {x_hat, y_hat, residual, x_err, t}` | — |
| 7 | Observer gain L | `Matrix L (n×p)` | `structure ObserverGain` |
| 8 | Error dynamics matrix (A−LC) | `obs->A_obs` | — |
| 9 | Estimation error e = x − x̂ | `st->x_err` | — |
| 10 | Innovation/residual y − Cx̂ | `st->residual` | — |
| 11 | Eigenvalue result | `EigenResult {n, values}` | — |
| 12 | Observability matrix O | via `observability_matrix()` | `def ObservabilityMatrix` |

## L2: Core Concepts — Complete

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Observability | `is_observable()`, PBH test, observability matrix |
| 2 | Detectability | `is_detectable()` — stable unobservable modes |
| 3 | Duality principle | `observer_gain_dual_ackermann()` — L = K^T |
| 4 | Observer convergence | `observer_is_stable()`, `observer_convergence_rate()` |
| 5 | Exponential convergence | `error_convergence_bound()` — alpha, M parameters |
| 6 | Full-order vs reduced-order | Dimension n vs n-p (in observer_types.h) |
| 7 | Separation principle (observer part) | Error dynamics independent of u (documented) |
| 8 | Observer bandwidth concept | Bandwidth-speed-noise trade-off analysis |

## L3: Mathematical Structures — Complete

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Observability matrix O = [C; CA; ...] | `observability_matrix()` |
| 2 | PBH eigenvector test | `pbh_observability_test()` |
| 3 | Observability Gramian | `observability_gramian()` |
| 4 | Observable canonical form | `observable_canonical_form()` |
| 5 | Kronecker (observability) indices | `observability_indices()` |
| 6 | Unobservable subspace dimension | `unobservable_subspace_dimension()` |
| 7 | Dual controllability matrix | `dual_controllability_matrix()` |
| 8 | Observer canonical form check | `observer_is_canonical()` |
| 9 | Observer transfer function | `observer_transfer_function_y()` |
| 10 | Observer DC gain | `observer_dc_gain()` |

## L4: Fundamental Laws — Complete

| # | Theorem | C Verification | Lean Statement |
|---|---------|---------------|----------------|
| 1 | Dual Wonham: observable ⇔ arbitrary pole placement | `observer_gain_dual_ackermann()` | `dual_pole_placement_for_observer` |
| 2 | Error dynamics: ė = (A−LC)e | `error_dynamics_matrix()` | `observer_error_independence` |
| 3 | Lyapunov stability of error | `error_lyapunov_matrix()`, `error_is_exponentially_stable()` | — |
| 4 | Gershgorin circle theorem | `eigen_gershgorin_disks()` | — |
| 5 | Observer convergence theorem | `error_convergence_bound()` | `observer_convergence` |
| 6 | PBH observability test | `pbh_observability_test()` | — |
| 7 | Separation theorem (observer part) | Error dynamics independent of u | (documented) |

## L5: Computational Methods — Complete

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Dual Ackermann formula | `observer_gain_dual_ackermann()` |
| 2 | Dual Bass-Gura formula | `observer_gain_dual_bass_gura()` |
| 3 | Characteristic polynomial matching | `observer_gain_charpoly_match()` |
| 4 | Sylvester equation method | `observer_gain_sylvester()` |
| 5 | Eigenstructure (spectral) assignment | `observer_gain_spectral()` |
| 6 | MIMO dyadic reduction | `observer_gain_mimo_dyadic()` |
| 7 | Robust MIMO (condition number opt) | `observer_gain_mimo_robust()` |
| 8 | Forward Euler integration | `observer_step_euler()` |
| 9 | RK4 integration | `observer_step_rk4()` |
| 10 | Observer simulation | `observer_simulate()`, `observer_simulate_with_error()` |
| 11 | Error propagation (matrix exponential) | `error_propagation()` |
| 12 | Error ellipsoid propagation | `error_ellipsoid_propagation()` |
| 13 | Steady-state error covariance | `error_steady_state_covariance()` |
| 14 | Settling time computation | `error_settling_time()` |
| 15 | L2/Linf gain computation | `error_l2_gain()`, `error_linf_gain()` |
| 16 | QR algorithm (eigenvalues) | `eigen_compute()` |
| 17 | Power/inverse/Rayleigh iteration | `eigen_power_iteration()` etc. |
| 18 | LU decomposition | `matrix_lu_decomposition()`, `matrix_solve()` |
| 19 | Lyapunov equation solver | `matrix_lyapunov_solve()` |
| 20 | Bandwidth design (geometric) | `observer_bandwidth_geometric()` |
| 21 | Butterworth pole pattern | `observer_bandwidth_butterworth()` |
| 22 | Bessel pole pattern | `observer_bandwidth_bessel()` |
| 23 | ITAE optimal pole pattern | `observer_bandwidth_itae()` |
| 24 | Timescale specification | `observer_bandwidth_timescale()` |
| 25 | Settling-time specification | `observer_bandwidth_settling_time()` |
| 26 | Noise propagation analysis | `observer_noise_propagation()` |
| 27 | Sensitivity function | `observer_sensitivity_freq()` |

## L6: Canonical Systems — Complete

| # | System | Example File |
|---|--------|-------------|
| 1 | DC motor (velocity estimation) | `examples/example_dc_motor_observer.c` |
| 2 | Double integrator (canonical SISO) | `examples/example_double_integrator.c` |
| 3 | Flexible beam (4th-order structure) | `examples/example_flexible_beam.c` |

## L7: Applications — Partial+ (2+)

| # | Application | Evidence |
|---|-------------|---------|
| 1 | DC motor servo / automotive EPS | `example_dc_motor_observer.c` — encoder-only feedback |
| 2 | Flexible structure / robotics | `example_flexible_beam.c` — tip position measurement |
| 3 | Aerospace GNC (documented) | Observer for spacecraft attitude estimation |
| 4 | Process control (documented) | Concentration estimation from temperature |

## L8: Advanced Topics — Partial+ (3+)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Robust observer (condition number optimization) | `observer_gain_mimo_robust()` |
| 2 | Structured robustness (mu analysis) | `error_structured_singular_value()` |
| 3 | Loop Transfer Recovery (LTR) | `observer_ltr_recovery_error()` |
| 4 | Adaptive bandwidth scheduling | `observer_adaptive_bandwidth()` |
| 5 | Monte Carlo robustness verification | `observer_monte_carlo_robustness()` |
| 6 | Robust stability margin | `observer_disk_margin()` |

## L9: Research Frontiers — Partial

| # | Topic | Evidence |
|---|-------|---------|
| 1 | Cyber-physical security (observer residuals) | Documented in error_dynamics.h |
| 2 | Learning-augmented observers | Documented |
| 3 | Distributed observers (multi-agent) | Documented |
| 4 | Nonlinear observer extensions | Documented in error_dynamics analysis |
