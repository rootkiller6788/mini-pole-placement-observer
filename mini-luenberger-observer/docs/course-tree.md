# Prerequisite Dependency Tree — mini-luenberger-observer

## Prerequisites

```
mini-luenberger-observer
├── mini-state-space-models [required]
│   ├── Linear algebra (matrices, eigenvalues)
│   └── State-space representation (A,B,C,D)
├── mini-observability [required]
│   └── Observability matrix, rank test, PBH test
├── mini-controllability [dual concept]
│   └── Controllability ↔ dual observability
├── mini-state-feedback [required]
│   └── Pole placement for dual observer design
├── mini-similarity-transform [useful]
│   └── Canonical forms (observable canonical form)
├── mini-stability-routh-hurwitz [useful]
│   └── Routh array for error stability check
├── mini-linear-algebra-control [required]
│   └── Matrix operations, eigenvalue computation
└── mini-ode-fundamentals [required]
    └── ODE solver, integration methods
```

## Postrequisites (modules that depend on this)

```
mini-luenberger-observer → depends on by
├── mini-full-order-observer
├── mini-reduced-order-observer
├── mini-observer-based-control
├── mini-separation-principle
└── mini-kalman-estimation (observer→filter continuum)
```

## Learning Sequence

1. State-space fundamentals → define (A,B,C) matrices
2. Observability → verify the system can be estimated
3. Observer gain design → compute L via pole placement
4. Error dynamics → verify (A−LC) is Hurwitz
5. Observer operation → implement predict-correct cycle
6. Closed-loop analysis → Separation Principle verification
7. Applications → DC motor, inverted pendulum, etc.
