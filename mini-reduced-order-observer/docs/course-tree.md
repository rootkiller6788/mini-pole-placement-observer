# Prerequisite Dependency Tree: mini-reduced-order-observer

## Predecessor Modules (Must be understood first)

```
mini-reduced-order-observer
├── mini-state-space-theory (L4: observability, detectability, canonical forms)
│   └── mini-linear-algebra-control (L3: matrix ops, eigenvalues, Lyapunov)
│       └── mini-control-mathematics (L1: definitions, math foundations)
├── mini-pole-placement-siso (L5: pole placement methods)
│   └── mini-root-locus-method (L5: pole location design)
├── mini-luenberger-observer (L2: full-order observer theory)
│   └── mini-full-order-observer (L1: observer structure)
├── mini-separation-principle (L4: combined controller+observer)
└── mini-duality-theory (L2: control ↔ observation duality)
```

## Knowledge Dependencies

### Required Prerequisites
1. **Linear Algebra**: Matrix operations, eigenvalues, rank, inverse, linear equations
2. **State-Space Theory**: Controllability, observability, detectability, stabilizability
3. **Pole Placement**: Ability to place closed-loop poles arbitrarily
4. **Full-Order Observer**: Understanding of Luenberger observer structure
5. **Lyapunov Stability**: LMI conditions, Lyapunov equation solutions

### Concurrent Modules
- mini-observer-based-control: Uses this module's observers with state feedback
- mini-kalman-estimation: Stochastic counterpart (optimal reduced-order Kalman)

### Successor Modules
- mini-stochastic-control: Noise-driven systems requiring reduced-order estimation
- mini-automation-application-systems: End-to-end industrial applications

## Learning Path (MIT 6.241 → Observer Module)

1. **Week 1**: Review state-space modeling, similarity transforms
2. **Week 2**: Observability conditions, canonical forms
3. **Week 3**: Full-order Luenberger observer design
4. **Week 4**: **Reduced-order observer theory** (this module)
   - Separation transformation (C → [I 0])
   - Observer gain design via duality
   - Innovation form and state reconstruction
5. **Week 5**: Observer-based control, separation principle
6. **Week 6**: Optimal reduced-order observers (Kalman duality)
