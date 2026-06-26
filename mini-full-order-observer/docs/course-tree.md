# Course Tree — mini-full-order-observer

## Prerequisites

```
mini-state-space-theory/ (Module 6)
├── mini-state-space-models/     → LTI system definition (A,B,C,D)
├── mini-controllability/        → Controllability tests (dual: observability)
├── mini-observability/          → Observability matrix, PBH test, Gramian
├── mini-canonical-forms/        → Observer canonical form
├── mini-similarity-transform/   → Coordinate transforms for observer design
└── mini-pole-placement-siso/    → Ackermann formula (dual for observer gain)

mini-classical-compensator/ (Module 5)
└── Frequency domain concepts    → Bandwidth, sensitivity functions

mini-control-mathematics/ (Module 0)
└── Linear algebra, eigenvalues  → QR algorithm, LU decomposition
```

## What This Module Provides

```
mini-full-order-observer/
├── Full-order observer structure & dynamics
├── Observer gain design (dual Ackermann, Bass-Gura, ...)
├── Observer error dynamics analysis
├── Observer bandwidth design (Butterworth, Bessel, ITAE)
├── Robustness analysis (mu, LTR, Monte Carlo)
└── Full-order vs reduced-order comparison
```

## Downstream Dependencies

```
mini-full-order-observer/
├──→ mini-luenberger-observer/       (generalizes to reduced-order)
├──→ mini-reduced-order-observer/    (contrast: n vs n-p dimension)
├──→ mini-separation-principle/      (observer-based control)
├──→ mini-kalman-estimation/         (optimal observer = Kalman filter)
└──→ mini-observer-based-control/    (applications of observer)
```
