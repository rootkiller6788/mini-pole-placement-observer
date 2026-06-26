# mini-pole-placement-siso

**SISO Pole Placement & Luenberger Observer Design**

Pole placement (eigenvalue assignment) and Luenberger observer theory
for single-input single-output linear time-invariant systems.

## Module Status: COMPLETE

- **L1**: Complete (12 struct definitions)
- **L2**: Complete (6 core concepts)
- **L3**: Complete (8 math structures)
- **L4**: Complete (6 theorems with C + Lean verification)
- **L5**: Complete (13 algorithms)
- **L6**: Complete (3 canonical systems)
- **L7**: Complete (4 applications)
- **L8**: Partial (3/5 advanced topics)
- **L9**: Partial (documented, not implemented)

### Line Count
- include/ + src/: **3,267 lines** (threshold: 3,000)

## Core Definitions

| Type | Description |
|------|-------------|
| `siso_system_t` | SISO state-space system (A, B, C, D) |
| `state_feedback_t` | Feedback gain K with closed-loop A |
| `pole_spec_t` | Desired pole locations (real/imag parts) |
| `placement_result_t` | Pole placement result with diagnostics |
| `controllability_t` | Kalman rank condition analysis |
| `observability_t` | Dual observability analysis |
| `full_order_observer_t` | Full-order Luenberger observer |
| `reduced_order_observer_t` | Reduced-order observer (Luenberger, 1971) |
| `observer_gain_t` | Observer gain L with A-LC matrix |
| `observer_error_t` | Observer error state and history |

## Core Theorems

### Ackermann's Formula (1972)
```
K = e_n^T * C^{-1} * alpha_c(A)
```
where C = [B, AB, ..., A^{n-1}B] is the controllability matrix.

### Bass-Gura Formula (1965)
```
K = (alpha - a)^T * T^{-1}
```
where T = C * W (controllability canonical transformation).

### Kalman Duality (1960)
```
(A,B) controllable <=> (A^T, B^T) observable
Observer gain L = K_dual^T for dual system.
```

### Separation Principle (Luenberger, 1964)
```
eigenvalues(A_cl) = eigenvalues(A - BK) U eigenvalues(A - LC)
```
Controller and observer can be designed independently.

### Observer Error Dynamics
```
de/dt = (A - LC) * e,   e = x - x_hat
```
Convergence rate = min_i |Re(lambda_i(A - LC))|.

## Core Algorithms

| Algorithm | Location | Complexity |
|-----------|----------|------------|
| Controllability matrix | `controllability_matrix` | O(n^3) |
| Ackermann pole placement | `ackermann_pole_placement` | O(n^3) |
| Bass-Gura pole placement | `bass_gura_pole_placement` | O(n^3) |
| Faddeev-Leverrier char poly | `characteristic_polynomial` | O(n^4) |
| Matrix polynomial (Horner) | `matrix_polynomial` | O(m n^3) |
| Dual observer gain | `dual_observer_gain_via_ackermann` | O(n^3) |
| QR eigenvalue (Francis) | `mat_eigen_qr` | O(k n^3) |
| Hessenberg reduction | `householder_tri` | O(n^3) |
| Sylvester solver | `sylvester_solve` | O((nm)^3) |
| Full-order observer update | `full_order_observer_update` | O(n^2) |

## Canonical Problems

| Problem | Example | Key Concept |
|---------|---------|-------------|
| Inverted pendulum | `example_inverted_pendulum.c` | Unstable system pole placement |
| DC motor | `example_dc_motor.c` | Observer for velocity/current |
| Mass-spring-damper | `example_mass_spring.c` | Observer-based output feedback |

## Nine-School Course Mapping

| School | Course(s) | Coverage |
|--------|-----------|----------|
| MIT | 6.241, 6.302 | State feedback, eigenvalue assignment |
| Stanford | ENGR207B, ENGR209A | Pole placement, observers |
| Berkeley | ME132, ME232 | Controllability, observer design |
| Caltech | CDS 110, CDS 212 | Ackermann, robust placement |
| ETH | 151-0555, 151-0563 | Luenberger observer, robustness |
| Cambridge | 3F2, 4F2 | Duality, separation principle |
| Georgia Tech | ECE 6550, AE 6530 | Error dynamics, optimal observer |
| Purdue | ECE 602, ME 6401 | Pole placement, observer design |
| Tsinghua | Modern Control, Robust Control | Complete SISO coverage |

## Building

```bash
make          # Build static library (libpoleplacement.a)
make test     # Build and run all 13 tests
make examples # Build all 3 example programs
make clean    # Remove build artifacts
```

## Directory Structure

```
mini-pole-placement-siso/
  Makefile
  README.md
  include/         5 headers (472 lines)
    pole_placement.h, observer.h, matrix_utils.h,
    ackerbass.h, system_defs.h
  src/             5 C + 1 Lean (2795 lines)
    pole_placement.c, observer_design.c, ackerbass.c,
    matrix_utils.c, output_feedback.c, pole_placement.lean
  tests/           3 test suites (13 tests)
  examples/        3 end-to-end examples
  docs/            5 knowledge documents
```
