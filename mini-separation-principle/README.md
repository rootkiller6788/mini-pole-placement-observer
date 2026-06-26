# mini-separation-principle

**The Separation Principle** — controller and observer can be designed independently for LTI systems.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (4 applications: DC motor, inverted pendulum, NASA GNC, MagLev)
- **L8**: Partial+ (3 advanced topics: LTR, stochastic separation, reduced-order observer)
- **L9**: Partial (4 frontier topics documented)

**Score: 16/18** (Complete=2, Partial=1, Missing=0)

## Line Count
- include/ + src/: **5,232 lines** (threshold: 3,000) ✅
- include/: 6 header files (1,439 lines)
- src/: 7 C source files + 1 Lean file (3,793 lines)
- tests/: 1 test suite, 27 assertions
- examples/: 3 end-to-end demos

## Core Definitions (L1)
- State-space system: x' = A x + B u, y = C x
- State feedback gain K and closed-loop matrix: A - B K
- Luenberger observer: x_hat' = A x_hat + B u + L(y - C x_hat)
- Observer error dynamics: e' = (A - L C) e
- Separation compensator: combined 2n-dimensional closed-loop
- Transfer function and rational polynomial representation
- Matrix (row-major), Vector, Complex data types
- Bode frequency response data

## Core Theorems (L4)
- **Separation Theorem**: eig(A_cl) = eig(A - B K) ∪ eig(A - L C)
- **Wonham Pole Placement Theorem**: arbitrary pole placement ⇔ (A,B) controllable
- **Dual Observer Theorem**: arbitrary observer poles ⇔ (A,C) observable
- **Certainty Equivalence**: u = -K·x_hat is optimal under partial information
- **Block Triangular Form**: T⁻¹·A_cl·T = [A-BK, BK; 0, A-LC]
- PBH test for controllability and observability at eigenvalues
- Gershgorin circle theorem for eigenvalue bounds

## Core Algorithms (L5)
- Ackermann formula for SISO pole placement
- Bass-Gura formula (alternative numerically)
- Dual Ackermann for observer gain design
- QR algorithm (Francis double-shift) for eigenvalues
- Power iteration, inverse iteration, Rayleigh quotient iteration
- Hessenberg reduction via Householder transformations
- LU decomposition with partial pivoting
- Leverrier-Faddeev algorithm for characteristic polynomial
- Leverrier algorithm for state-space to transfer function
- Bode plot computation (magnitude in dB, phase in degrees)
- Gain margin and phase margin computation
- LQG synthesis: iterative CARE/FARE solver
- Loop Transfer Recovery (Doyle-Stein procedure)
- Reduced-order observer design (Luenberger, 1971)

## Canonical Problems (L6)
- Double integrator with observer-based control
- DC motor: angle measurement only, velocity estimated
- Inverted pendulum: cart position + pendulum angle measured
- Separation principle numerical verification (random systems)

## Applications (L7)
- **DC motor servo control** with encoder-only feedback (automotive EPS)
- **Inverted pendulum stabilization** (hovering vehicles, Segway, F-35 concept)
- **NASA spacecraft GNC**: attitude estimation from star tracker + gyro
- **MagLev suspension**: position-only measurement with velocity observer
- **Process industry**: distillation column with unmeasured compositions

## Advanced Methods (L8)
- Loop Transfer Recovery at plant input and output
- Stochastic separation principle (LQG synthesis)
- Reduced-order observer (n-p dimensional)
- Gain margin analysis for state feedback systems
- Robust observer design with stability margin

## Research Frontiers (L9)
- Cyber-physical privacy: sensor attack detection via observer residuals
- Learning-based observers (neural network state estimation)
- Nonlinear separation principle bounds
- Networked control with separation constraints

## Nine-School Course Alignment

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 6.241, 6.302 | LQR, separation, observer-based compensation |
| Stanford | ENGR 207B, 209A | Pole placement, observers, duality |
| Berkeley | ME 232, EE 221A | Observer design, PBH test, Kalman decomposition |
| Caltech | CDS 110, 212 | Separation principle, LTR, certainty equivalence |
| ETH | 227-0216 | LQG synthesis, separation theorem |
| Cambridge | 3F2, 4F3 | Pole placement, observer design |
| Georgia Tech | ECE 6550 | Observer error dynamics, stability |
| Purdue | ME 675 | MIMO pole placement, reduced-order observers |
| Tsinghua | Modern Control | State feedback, observers, separation |

## Build and Test
```
make           # compile all source files
make test      # run test suite (27 assertions)
make examples  # run 3 end-to-end demos
make clean     # remove build artifacts
```

## Directory Structure
```
mini-separation-principle/
├── Makefile
├── README.md                        ← This file
├── include/ (6 headers)
│   ├── matrix.h                     # Matrix/Vector data types + linear algebra
│   ├── vector.h                     # Vector operations
│   ├── eigen.h                      # Eigenvalue computation + stability tests
│   ├── pole_placement.h             # State feedback pole placement algorithms
│   ├── observer_design.h            # Luenberger observer + reduced-order design
│   ├── separation_principle.h       # Separation theorem + compensator synthesis
│   └── compensator.h                # Transfer function + frequency response
├── src/ (7 C + 1 Lean)
│   ├── matrix.c                     # Matrix implementation (660 lines)
│   ├── vector.c                     # Vector implementation (249 lines)
│   ├── eigen.c                      # QR algorithm, power iteration (610 lines)
│   ├── pole_placement.c             # Ackermann, Bass-Gura (491 lines)
│   ├── observer_design.c            # Dual observer, Kalman gain (563 lines)
│   ├── separation_principle.c       # Compensator synthesis, simulation (565 lines)
│   ├── compensator.c                # TF, Bode, LTR (655 lines)
│   └── separation_proofs.lean       # Lean 4 formalization
├── tests/
│   └── test_separation.c            # 27 assertions covering all layers
├── examples/ (3 end-to-end demos)
│   ├── dc_motor_observer.c          # DC motor control with observer
│   ├── inverted_pendulum_obs.c      # Pendulum stabilization (4th-order)
│   └── separation_verification.c    # Random system verification
└── docs/ (5 knowledge documents)
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

## Key Insight

The Separation Principle is the mathematical justification for modular control design:

```
1. Design state feedback K as if full state were available
2. Design observer L to estimate the state
3. Combine: u = -K·x_hat
4. Result: closed-loop eigenvalues are the UNION of controller + observer eigenvalues
```

This means the controller and observer **do not interfere** with each other's stability properties.
