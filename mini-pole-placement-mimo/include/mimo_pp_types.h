/**
 * @file mimo_pp_types.h
 * @brief MIMO Pole Placement — Core Type Definitions
 *
 * Defines fundamental data structures for MIMO state-space systems
 * and pole placement control design.
 *
 * L1: All core struct/typedef/enum definitions
 * L2: Parameterization structures for non-unique feedback gains
 * L3: Matrix algebra types (dense, factored forms)
 *
 * Course alignment:
 *   MIT 6.245, Stanford ENGR207B, Berkeley ME232,
 *   Caltech CDS 212, Cambridge 4F2, ETH 151-0555
 *
 * References:
 *   Wonham, "Linear Multivariable Control" (1979)
 *   Kailath, "Linear Systems" (1980)
 */

#ifndef MIMO_PP_TYPES_H
#define MIMO_PP_TYPES_H

#include <stddef.h>
#include <stdbool.h>

/* ===================================================================
 * L1: Fundamental matrix types for MIMO systems
 * =================================================================== */

/** Dense real matrix, row-major: data[row*cols+col] */
typedef struct {
    int     rows;
    int     cols;
    double *data;
} Matrix;

/** Dense complex matrix with separate real/imag storage */
typedef struct {
    int     rows;
    int     cols;
    double *re;
    double *im;
} ComplexMatrix;

/** Vector of eigenvalues */
typedef struct {
    int      n;
    double  *re;
    double  *im;
} Eigenvalues;

/** QR decomposition: A = Q*R */
typedef struct {
    Matrix *Q;
    Matrix *R;
} QRDecomp;

/** SVD: A = U*S*V^T */
typedef struct {
    Matrix *U;
    Matrix *Vt;
    double *S;
    int     rank;
} SVD;

/* ===================================================================
 * L1: MIMO state-space system
 *   ẋ = A x + B u
 *   y = C x + D u
 * =================================================================== */

typedef struct {
    int      n;           /* states */
    int      m;           /* inputs */
    int      p;           /* outputs */
    double  *A;           /* n×n system matrix */
    double  *B;           /* n×m input matrix */
    double  *C;           /* p×n output matrix */
    double  *D;           /* p×m feedthrough */
} MimoSystem;

typedef struct {
    int      n, m, p;
    double  *Ad, *Bd, *Cd, *Dd;
    double   Ts;
} MimoSystemDiscrete;

/* ===================================================================
 * L1: Controllability structures
 * =================================================================== */

/** Controllability matrix C = [B AB A²B ... A^{n-1}B], n×(n*m) */
typedef struct {
    Matrix *Cmat;
    int     rank;
    bool    controllable;
} ControllabilityMatrix;

/**
 * Controllability indices κ₁,...,κₘ for MIMO systems.
 * Σκᵢ = n, each κᵢ is the number of columns contributed by input i
 * to the linearly independent basis of the controllability matrix.
 */
typedef struct {
    int      m;
    int     *kappa;
    int      sum;
    int     *selection;   /* which columns form basis, length n */
} ControllabilityIndices;

/** Kronecker canonical form of (A,B) under (TAT⁻¹, TB) */
typedef struct {
    int      n, m;
    int     *kappa;
    double  *T;           /* transformation matrix, n×n */
    double  *Tinv;        /* inverse transformation, n×n */
    double  *Ac;          /* canonical A, n×n */
    double  *Bc;          /* canonical B, n×m */
} KroneckerCanonical;

/* ===================================================================
 * L1: State feedback and closed-loop structures
 * =================================================================== */

/** Feedback gain K (m×n), with optional precompensator N (m×p) */
typedef struct {
    int      m;
    int      n;
    double  *K;           /* m×n feedback gain */
    double  *N;           /* m×p precompensator (may be NULL) */
    bool     has_precomp;
} StateFeedbackGain;

/** Closed-loop system: Acl = A-BK, Bcl = BN, Ccl = C-DK, Dcl = DN */
typedef struct {
    double  *Acl;          /* n×n */
    double  *Bcl;          /* n×p */
    double  *Ccl;          /* p×n */
    double  *Dcl;          /* p×p */
} ClosedLoopSystem;

/* ===================================================================
 * L1: Pole specification types
 * =================================================================== */

typedef enum {
    POLE_SPEC_EIGENVALUES,   /* explicit eigenvalue list */
    POLE_SPEC_POLYNOMIAL,    /* desired char poly coefficients */
    POLE_SPEC_REGION,        /* LMI region specification */
    POLE_SPEC_DAMPING_FREQ   /* natural freq + damping per mode */
} PoleSpecType;

typedef enum {
    LMI_REGION_LEFT_HALF_PLANE,  /* Re(s) < alpha */
    LMI_REGION_DISK,             /* |s+q| < r */
    LMI_REGION_CONIC_SECTOR,     /* |Im(s)| < tan(theta)*|Re(s)| */
    LMI_REGION_VERTICAL_STRIP,   /* alpha < Re(s) < beta */
    LMI_REGION_INTERSECTION
} LmiRegionType;

typedef struct {
    PoleSpecType  type;
    int           n;            /* number of poles */
    double       *ev_re;        /* desired eigenvalue real parts */
    double       *ev_im;        /* desired eigenvalue imag parts */
    double       *poly_coeffs;  /* char poly coeffs (length n+1) */
    LmiRegionType region_type;
    double        region_alpha;
    double        region_beta;
    double        region_r;
    double        region_q;
    double        region_theta;
} PoleSpec;

typedef enum {
    PP_ACKERMANN_MIMO,
    PP_BASS_GURA,
    PP_DIRECT_CANONICAL,
    PP_KNV_ROBUST,
    PP_EIGENSTRUCTURE,
    PP_LYAPUNOV,
    PP_LMI,
    PP_MINIMUM_NORM
} PolePlacementMethod;

/* ===================================================================
 * L2: Parameterization of all solutions, metrics
 * =================================================================== */

/** All K = K0 + ΣαᵢFᵢ achieving given closed-loop spectrum */
typedef struct {
    int      m, n;
    int      dof;          /* degrees of freedom = m*n - n */
    double  *K0;           /* particular solution, m×n */
    double  *F_basis;      /* nullspace basis, (m*n)×dof */
} GainParameterization;

typedef struct {
    double   norm_K;
    double   condition_cl;
    double   gain_margin;
    double   phase_margin;
    double   sensitivity_peak;
    double   max_eig_sensitivity;
} GainMetrics;

/* ===================================================================
 * L3: Matrix decompositions
 * =================================================================== */

typedef struct {
    Matrix  *LU;
    int     *pivot;
    int      info;
} LUDecomp;

typedef struct {
    Matrix  *H;            /* upper Hessenberg */
    Matrix  *Q;            /* orthogonal transformation */
} HessenbergForm;

/** Real Schur form: A = Q*T*Q^T, T quasi-upper-triangular */
typedef struct {
    Matrix  *T;
    Matrix  *Q;
    double  *wr;           /* eigenvalue real parts */
    double  *wi;           /* eigenvalue imag parts */
    int      n;
} SchurDecomp;

/* ===================================================================
 * L3: Eigenstructure specification
 * =================================================================== */

typedef struct {
    double   lambda_re, lambda_im;
    double  *v_desired;    /* desired eigenvector shape, n entries */
    double  *v_weights;    /* entry weights for matching, n entries */
} EigenstructureSpec;

/* ===================================================================
 * L3: Lyapunov and Sylvester equations
 * =================================================================== */

/** AX + XA^T + Q = 0 */
typedef struct {
    int      n;
    double  *A;
    double  *Q;
    double  *X;
    bool     solved;
} LyapunovEquation;

/** AX + XB = C */
typedef struct {
    int      n, m;
    double  *A, *B, *C, *X;
    bool     solved;
} SylvesterEquation;

/* ===================================================================
 * L4-L5: Algorithmic states
 * =================================================================== */

/** Kautsky-Nichols-Van Dooren robust pole placement state */
typedef struct {
    int      n, m;
    int      max_iter;
    double   tol;
    int      iteration;
    double   residual;
    double  *X;
    double  *Lambda;
    bool     converged;
} KnvState;

/** LMI feasibility problem state */
typedef struct {
    int      n, m;
    int      n_vars;
    double  *F;
    double  *x;
    double   t;
    bool     feasible;
} LmiState;

/** Pre-allocated workspace for iterative computations */
typedef struct {
    int      n, m;
    double  *work1;
    double  *work2;
    double  *work3;
    int     *iwork;
    bool     allocated;
} PolePlacementWorkspace;

/* ===================================================================
 * Error codes
 * =================================================================== */

typedef enum {
    MIMO_PP_SUCCESS               =  0,
    MIMO_PP_ERR_NOT_CONTROLLABLE  = -1,
    MIMO_PP_ERR_DIM_MISMATCH      = -2,
    MIMO_PP_ERR_SINGULAR          = -3,
    MIMO_PP_ERR_NO_CONVERGENCE    = -4,
    MIMO_PP_ERR_INVALID_POLES     = -5,
    MIMO_PP_ERR_MEMORY            = -6,
    MIMO_PP_ERR_NULL_POINTER      = -7,
    MIMO_PP_ERR_NUMERIC           = -8,
    MIMO_PP_ERR_NOT_IMPLEMENTED   = -9,
    MIMO_PP_ERR_POLE_OUT_OF_REGION = -10
} MimoPPError;

#endif /* MIMO_PP_TYPES_H */