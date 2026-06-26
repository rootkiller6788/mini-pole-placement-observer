# Course Tree — mini-separation-principle

## Prerequisites (must know before this module)

### Direct Dependencies
1. **Linear Algebra**: Matrix operations, eigenvalues/eigenvectors, LU decomposition, rank
2. **State-Space Theory**: State-space representation, state transition matrix, controllability/observability
3. **Pole Placement**: Ackermann formula, Wonham theorem, controller design
4. **Observer Theory**: Luenberger observer, observer error dynamics, duality

### Indirect Dependencies
5. **Differential Equations**: ODE stability, matrix exponential
6. **Optimal Control** (for LQG): LQR, Riccati equation, Kalman filter
7. **Transfer Functions** (for frequency analysis): Bode plots, stability margins

## Module Internal Dependencies
```
Definitions (L1)
  └── Controllability/Observability (L2)
        ├── Pole Placement (L5)
        │     └── Controller Design
        ├── Observer Design (L5)
        │     └── Observer Gain L
        └── Separation Theorem (L4)
              └── Combined Compensator (L5)
                    ├── Simulation (L6)
                    ├── Compensator TF (L6)
                    └── LTR (L8)
```

## What this module enables (downstream)
- Observer-based robust control (H∞, μ-synthesis)
- Kalman filtering and stochastic separation (next module)
- Model predictive control with state estimation
- Fault detection via observer residuals
- Adaptive observers for parameter estimation
