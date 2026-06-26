# Course Tree — mini-pole-placement-siso

## Prerequisites
- `mini-control-mathematics` (linear algebra, eigenvalues, matrix theory)
- `mini-system-modeling` (state-space models, transfer functions)
- `mini-time-domain-analysis` (stability, transient response)
- `mini-state-space-theory` (controllability, observability, canonical forms)

## Dependencies Within Module
```
mini-pole-placement-siso
  |
  +-- pole_placement.h/c        (Ackermann, Bass-Gura, controllability)
  +-- observer.h / observer_design.c  (Luenberger observer, dual design)
  +-- ackerbass.h/c             (Ackermann/Bass-Gura auxiliaries)
  +-- matrix_utils.h/c          (Linear algebra: QR, Hessenberg, etc.)
  +-- output_feedback.c         (Separation principle, observer-based control)
```

## Downstream Dependencies
- `mini-kalman-estimation` (observer theory is prerequisite for Kalman filter)
- `mini-stochastic-control` (LQG = LQR + Kalman observer)
- `mini-separation-principle` (formal proof of separation)
- `mini-observer-based-control` (applications)

## Knowledge Precedence
```
L1 Definitions
  -> L2 Concepts (controllability, observability, separation)
    -> L3 Mathematical Structures (companion forms, Hankel, Sylvester)
      -> L4 Fundamental Laws (Ackermann, Bass-Gura, duality)
        -> L5 Computational Methods (QR, Hessenberg, polynomial exp.)
          -> L6 Canonical Problems (pendulum, DC motor, mass-spring)
            -> L7 Applications (observer-based tracking, simulation)
              -> L8 Advanced (robustness, eigenvalue sensitivity)
                -> L9 Frontiers (nonlinear observers, H-infinity)
```
