# Course Tree — mini-observer-based-control

## Prerequisites
```
mini-state-space-models (L1-L3)
├── State-space representation (A,B,C,D)
├── Controllability and observability
└── Eigenvalue analysis

mini-state-feedback (L5-L6)
├── Pole placement (Ackermann, Bass-Gura)
├── LQR optimal control
└── Full-state feedback structure

mini-luenberger-observer (L5-L6)
├── Observer gain design via duality
├── Observer error dynamics
└── Reduced-order observers
```

## This Module: mini-observer-based-control
```
Observer-Based Control
├── Controller synthesis (K + L combined)
│   ├── Two-step design (Separation Principle)
│   ├── Pole placement for K
│   └── Duality-based observer for L
├── Separation Principle
│   ├── Theorem statement and proof
│   ├── Error-coordinate transformation
│   └── Numerical verification
├── Compensator Equivalence
│   ├── State-space realization
│   ├── Transfer function computation
│   └── Frequency-domain analysis
├── Advanced Topics
│   ├── Integral action + anti-windup
│   ├── LQG/LTR recovery
│   ├── Disturbance observer
│   ├── 2DOF architecture
│   └── Time-varying observer
└── Applications
    ├── Inverted pendulum
    ├── DC motor servo
    └── Quadrotor attitude
```

## Dependents
```
mini-kalman-estimation
├── Optimal state estimation
└── Sensor fusion

mini-stochastic-control
├── LQG control
└── Certainty equivalence in stochastic settings

mini-automation-application-systems
├── Aerospace GNC (quadrotor)
├── Motion control (DC motor)
└── Robotics (pendulum)
```
