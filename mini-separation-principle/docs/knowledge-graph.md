# Knowledge Graph — mini-separation-principle

## L1: Definitions (Complete ✅)
- State-space system: x' = A x + B u, y = C x (C struct: StateSpaceSystem)
- State feedback gain: u = -K x, closed-loop: A - B K (C struct: StateFeedback)
- Observer/Luenberger observer: x_hat' = A x_hat + B u + L(y - C x_hat) (C struct: LuenbergerObserver)
- Observer error dynamics: e' = (A - L C) e
- Compensator: observer-based output feedback (C struct: SeparationCompensator)
- Transfer function: G(s) = C (sI - A)^{-1} B + D (C struct: TransferFunction)
- Matrix/Vector data types with row-major storage
- Eigenvalues as Complex pairs
- Frequency response: Bode magnitude and phase (C struct: BodeData)

## L2: Core Concepts (Complete ✅)
- Separation principle: controller and observer designed independently
- Certainty equivalence: u = -K x_hat is optimal under partial information
- Controller-observer independence (deterministic separation)
- Controllability concept: can drive state to any value
- Observability concept: can reconstruct state from output
- Stabilizability: uncontrollable modes are stable
- Detectability: unobservable modes are stable
- Duality: observer design = controller design for dual system
- Observer convergence rate

## L3: Mathematical Structures (Complete ✅)
- Linear space operations on vectors/matrices
- LU decomposition with partial pivoting
- Kronecker product for Lyapunov equations
- Eigendecomposition and spectral analysis
- Controllability/Observability matrices
- Gramians and Hankel singular values
- Gershgorin circle theorem bounds
- Polynomial arithmetic for transfer functions
- Companion matrix for polynomial root finding
- Rational transfer function algebra (multiply, add, feedback)

## L4: Fundamental Laws (Complete ✅)
- Separation Theorem: eig(A_cl) = eig(A - B K) ∪ eig(A - L C) (C implementation + Lean statement)
- Wonham Pole Placement Theorem: arbitrary eigenvalues iff controllable
- Dual Observer Pole Placement Theorem
- PBH test for controllability/observability
- Lyapunov stability: Hurwitz matrix iff P > 0 exists
- Block triangular form via separation transformation T = [I 0; I -I]
- Internal stability of feedback interconnections
- Youla parameterization (conceptual)

## L5: Computational Methods (Complete ✅)
- Ackermann formula for SISO pole placement
- Bass-Gura formula (alternative to Ackermann)
- Sylvester equation method
- Dual Ackermann for observer design
- QR algorithm (Francis double-shift) for eigenvalues
- Power iteration, inverse iteration, Rayleigh quotient
- Hessenberg reduction for eigenvalue computation
- LU decomposition with partial pivoting
- Leverrier-Faddeev algorithm for characteristic polynomial
- Leverrier algorithm for state-space to transfer function
- Bode plot computation from transfer function
- Gain/phase margin computation
- Bilinear (Tustin) and ZOH discretization
- Combined compensator synthesis
- LQG synthesis (LQR + Kalman filter)
- Iterative CARE/FARE solver
- Loop Transfer Recovery (Doyle-Stein)

## L6: Canonical Problems (Complete ✅)
- DC motor with observer-based control (example)
- Inverted pendulum stabilization (example)
- Double integrator with observer
- Separation principle numerical verification (example)
- Reduced-order observer design
- Compensator transfer function analysis
- Stability margin computation for observer-based control

## L7: Applications (Partial+ ✅)
- DC motor control (industrial servo, automotive electric power steering)
- Inverted pendulum (hovering vehicles, Segway, F-35 flight control concept)
- NASA spacecraft GNC (state estimation from limited sensors)
- Process industry (distillation column with unmeasured states)
- MagLev suspension control (unstable with position-only measurement)

## L8: Advanced Topics (Partial+ ✅)
- Loop Transfer Recovery (LTR) at input and output (Doyle-Stein procedure)
- Stochastic separation principle (LQG = LQR + Kalman filter)
- Reduced-order observer (Luenberger, 1971)
- Observer-based robust control
- Time-varying separation (conceptual)
- Gain margin computation for state feedback

## L9: Research Frontiers (Partial ✅)
- Cyber-physical privacy in observer-based control
- Learning-based observers (neural network state estimation)
- Networked control with separation constraints
- Separation principle for nonlinear systems
