# Knowledge Graph — MIMO Pole Placement

## L1: Definitions

- MimoSystem (A, B, C, D matrices)
- Matrix, ComplexMatrix, Eigenvalues
- ControllabilityMatrix, ControllabilityIndices
- KroneckerCanonical
- StateFeedbackGain, ClosedLoopSystem
- PoleSpec, PoleSpecType, LmiRegionType
- PolePlacementMethod enum
- GainParameterization, GainMetrics
- QRDecomp, LUDecomp, SVD, HessenbergForm, SchurDecomp
- EigenstructureSpec
- LyapunovEquation, SylvesterEquation
- KnvState, LmiState, PolePlacementWorkspace
- MimoPPError codes

## L2: Core Concepts

- Non-uniqueness of feedback gain K in MIMO
- Degrees of freedom: m*n - n beyond eigenvalue placement
- Parameterization of all solutions: K = K0 + sum(alpha_i * F_i)
- Eigenstructure shaping for transient response
- Decoupling via eigenvector selection
- Robustness vs eigenvalue sensitivity trade-off
- Precompensator design for steady-state tracking

## L3: Mathematical Structures

- Dense matrix algebra (row-major storage)
- Matrix decompositions: LU (Doolittle), QR (Householder), Cholesky
- Hessenberg reduction, Real Schur form
- Singular Value Decomposition (via Jacobi on Gram matrix)
- Kronecker product and Kronecker sum
- Lyapunov equation: AX + XA^T + Q = 0
- Sylvester equation: AX + XB = C
- Characteristic polynomial (Leverrier-Faddeev)
- Matrix polynomial (Horner method)
- Gram-Schmidt orthogonalization
- Subspace projection

## L4: Fundamental Laws

- Wonham's Theorem (controllability <=> pole placement)
- Kalman rank condition for controllability
- Hautus test (rank condition at each eigenvalue)
- PBH eigenvector test
- Routh-Hurwitz stability criterion
- Lyapunov stability theorem (continuous + discrete)
- Separation principle (observer + feedback)
- Small-gain theorem for robust stability

## L5: Computational Methods

- MIMO Ackermann formula
- Bass-Gura method (via canonical form)
- Direct canonical form pole placement
- KNV robust pole placement algorithm
- Eigenstructure assignment
- Lyapunov-based pole placement
- LMI-based pole placement
- Bartels-Stewart algorithm (Sylvester)
- Kronecker-product Lyapunov solver
- Leverrier-Faddeev algorithm
- Jacobi eigenvalue method
- Routh-Hurwitz array construction

## L6: Canonical Systems

- A-4D Skyhawk lateral dynamics (4 states, 2 inputs)
- F-16 short-period longitudinal (2 states, 2 inputs)
- Quadrotor attitude control (6 states, 3 inputs)
- 2-DOF planar robot arm (4 states, 2 inputs)

## L7: Applications

- Aircraft flight control (MIL-F-8785C handling qualities)
- Rotorcraft GNC (attitude stabilization)
- Robotic manipulator control (decoupling)
- Combat aircraft control (F-16)

## L8: Advanced Topics

- KNV robust pole placement (condition minimization)
- H-infinity sensitivity norm
- Mu-analysis upper bound
- Parametric eigenvalue sensitivity
- H2-optimal pole placement (basic)
- Multivariable gain/phase margins
- Robust stability checking

## L9: Research Frontiers

- LMI-based pole placement in convex regions
- LMI feasibility checking
- Quadratic stability margin
- (Future: BMI optimization, randomized algorithms)
