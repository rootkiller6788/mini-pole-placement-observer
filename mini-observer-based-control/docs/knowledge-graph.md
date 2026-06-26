# Knowledge Graph — mini-observer-based-control

## L1: Definitions ✓ Complete
- ObserverBasedController struct (A,B,C,K,L,x_hat,N,n,m,p)
- OBCConfig (cl_poles, ob_poles, method, Q, R)
- OBCSimStep (t, x, x_hat, y, u, e, r)
- SeparationResult (fb/ob/cl eigenvalues, error, holds flag)
- ErrorCoordinateSystem (A11=A-BK, A12=BK, A22=A-LC)
- CompensatorTF (num, den, poles, zeros, dc_gain)
- CompensatorSS (A_c, B_c, C_c, D_c)
- IntegralOBC, AntiWindup, LQGLTRController
- DisturbanceOBC, TimeVaryingObserver, TwoDOF_OBC

## L2: Core Concepts ✓ Complete
- Observer-based output feedback structure
- State estimation + control fusion
- Certainty equivalence principle
- Compensator equivalence (state-space ↔ transfer function)
- Two-degree-of-freedom (2DOF) architecture
- Integral action for tracking
- Anti-windup for actuator saturation

## L3: Mathematical Structures ✓ Complete
- Augmented state-space [x; x_hat]
- Error coordinate transformation: [x; e] = [x; x-x_hat]
- Block triangular structure of error dynamics
- State-space to transfer function conversion
- Complex frequency response evaluation

## L4: Fundamental Laws ✓ Complete
- Separation Principle Theorem (Luenberger 1964)
- Certainty Equivalence Principle
- Closed-loop stability guarantee from component stability
- Doyle-Stein LTR asymptotic recovery theorem
- Internal stability of equivalent compensator

## L5: Computational Methods ✓ Complete
- Ackermann pole placement formula
- Observer gain via duality (A^T, C^T)
- QR eigenvalue algorithm with Hessenberg reduction
- Matrix exponential (scaling-and-squaring)
- Faddeev-Leverrier algorithm
- Gaussian elimination with partial pivoting
- Gauss-Jordan matrix inversion
- ZOH discretization
- Integral-augmented pole placement
- Anti-windup back-calculation
- Time-varying Riccati equation integration
- Bode frequency response computation

## L6: Canonical Systems ✓ Complete
- Inverted pendulum observer-based stabilization
- DC motor speed control with observer
- Quadrotor attitude control
- Double integrator (canonical controllable system)

## L7: Applications ✓ Complete (3)
- DC motor servo (industrial motion control)
- Quadrotor attitude (aerospace GNC)
- Inverted pendulum (control education benchmark)

## L8: Advanced Topics ✓ Partial+ (6/8)
- LQG/LTR synthesis (implemented)
- Disturbance observer (implemented)
- 2DOF controller architecture (implemented)
- Robust stability margin (implemented)
- Time-varying observer/Kalman-Bucy (implemented)
- Integral observer-based control (implemented)
- H-infinity observer (documented only)
- Sliding mode observer (documented only)

## L9: Research Frontiers ✓ Partial (documented)
- Event-triggered observer-based control
- Networked control with observers
- Learning-based observer design
- Quantum filtering and observers
