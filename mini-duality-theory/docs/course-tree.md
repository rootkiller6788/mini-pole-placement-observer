# Course Tree — Duality Theory

## Prerequisite Dependencies

```
Linear Algebra (MIT 18.06)
  └── Matrix operations, eigenvalues, SVD, transpose
      └── Duality Theory (THIS MODULE)
          ├── Adjoint operators (Hilbert space inner product)
          ├── Controllability ↔ Observability duality
          ├── Pole Placement ↔ Observer duality
          ├── Gramian duality (Balanced realization)
          └── LQR ↔ Kalman filter duality (LQG)

Differential Equations (MIT 18.03)
  └── State-space representation ẋ = Ax + Bu
      └── Duality Theory
          └── Lyapunov equation, ARE, FARE

Control Theory I (Classical)
  └── Transfer functions, frequency response
      └── Duality Theory
          └── State-space vs. frequency-domain duality

Probability & Statistics
  └── Random processes, covariance
      └── Duality Theory
          └── Kalman filter / LQG duality (stochastic side)
```

## Downstream Modules That Depend on Duality Theory

```
mini-duality-theory (THIS MODULE)
  ├── mini-full-order-observer
  │     └── Observer gains via dual pole placement
  ├── mini-luenberger-observer
  │     └── Luenberger observer = dual of state feedback
  ├── mini-kalman-estimation (in 8. mini-kalman-estimation/)
  │     └── Kalman filter = dual of LQR
  ├── mini-separation-principle
  │     └── Separation relies on LQR/Kalman duality
  └── mini-observer-based-control
        └── Combined controller + observer (duality in action)
```

## Learning Path

1. **Start**: Understand Φ(A,B,C) = (A^T, C^T, B^T) — the duality map
2. **Core**: Controllability ⇔ Observability (Kalman Duality Theorem)
3. **Design**: Observer gain L = K_dual^T (pole placement duality)
4. **Advanced**: LQR ⇔ Kalman filter (ARE/FARE duality, Separation Principle)
5. **Research**: Balanced realization, Hankel norm, LQG/LTR

## Research Frontiers (L9)
- **H∞ duality**: DGKF equations (Doyle-Glover-Khargonekar-Francis)
- **Nonlinear duality**: Hamilton-Jacobi-Bellman ↔ Zakai equations
- **Quantum duality**: Heisenberg picture observability, quantum filtering
- **Networked control duality**: Gossip algorithms, distributed Kalman
