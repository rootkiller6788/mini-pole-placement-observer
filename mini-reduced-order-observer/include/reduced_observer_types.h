/**
 * @file reduced_observer_types.h
 * @brief Core type definitions for reduced-order Luenberger observers
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: ReducedObserver, StatePartition, ObserverGain, ErrorDynamics structs
 *   L2: System decomposition into measured/unmeasured substates
 *   L3: Matrix partitions, coordinate transformations
 *   L4: Detectability, PBH observability test for reduced subsystem
 *
 * A reduced-order observer estimates only the unmeasurable states of a
 * linear time-invariant system, reducing the observer dimension from n
 * to n-p where p outputs are directly measured.
 *
 * Reference: Luenberger, D.G. (1971) "An Introduction to Observers"
 *            IEEE Trans. Automatic Control, 16(6), 596-602
 *            Chen, C.T. "Linear System Theory and Design" (4th Ed, 2013)
 *            Ogata, K. "Modern Control Engineering" (5th Ed, 2010)
 */

#ifndef MINI_REDUCED_OBSERVER_TYPES_H
#define MINI_REDUCED_OBSERVER_TYPES_H

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>

/* =========================================================================
 * L1: Forward declarations for matrix/vector ops (self-contained module)
 * ========================================================================= */

/**
 * @brief Simple dense matrix struct (self-contained, no external deps)
 */
typedef struct {
    double *data;
    int     rows;
    int     cols;
} RO_Matrix;

/**
 * @brief Simple vector struct
 */
typedef struct {
    double *data;
    int     size;
} RO_Vector;

/* --- Matrix creation / destruction --- */
RO_Matrix* ro_matrix_create(int rows, int cols);
RO_Matrix* ro_matrix_create_zero(int rows, int cols);
RO_Matrix* ro_matrix_create_identity(int n);
RO_Matrix* ro_matrix_create_copy(const RO_Matrix *src);
RO_Matrix* ro_matrix_create_from_array(const double *vals, int rows, int cols);
void       ro_matrix_free(RO_Matrix *m);

/* --- Matrix access --- */
double ro_matrix_get(const RO_Matrix *m, int i, int j);
void   ro_matrix_set(RO_Matrix *m, int i, int j, double val);

/* --- Matrix operations --- */
RO_Matrix* ro_matrix_add(const RO_Matrix *a, const RO_Matrix *b);
RO_Matrix* ro_matrix_sub(const RO_Matrix *a, const RO_Matrix *b);
RO_Matrix* ro_matrix_mult(const RO_Matrix *a, const RO_Matrix *b);
RO_Matrix* ro_matrix_transpose(const RO_Matrix *m);
RO_Matrix* ro_matrix_scale(const RO_Matrix *m, double scalar);
RO_Matrix* ro_matrix_inverse(const RO_Matrix *m);
double     ro_matrix_det(const RO_Matrix *m);
RO_Matrix* ro_matrix_solve(const RO_Matrix *A, const RO_Matrix *B);
int        ro_matrix_rank(const RO_Matrix *m);
void       ro_matrix_print(const RO_Matrix *m, const char *name);

/* --- Matrix decompositions --- */
RO_Matrix* ro_matrix_cholesky(const RO_Matrix *m);
RO_Matrix* ro_matrix_lyapunov_solve(const RO_Matrix *A, const RO_Matrix *Q);

/* --- Vector operations --- */
RO_Vector* ro_vector_create(int size);
RO_Vector* ro_vector_create_from_array(const double *vals, int size);
RO_Vector* ro_vector_create_copy(const RO_Vector *v);
void       ro_vector_free(RO_Vector *v);
double     ro_vector_get(const RO_Vector *v, int i);
void       ro_vector_set(RO_Vector *v, int i, double val);
RO_Vector* ro_vector_add(const RO_Vector *a, const RO_Vector *b);
RO_Vector* ro_vector_sub(const RO_Vector *a, const RO_Vector *b);
RO_Vector* ro_vector_scale(const RO_Vector *v, double scalar);
double     ro_vector_dot(const RO_Vector *a, const RO_Vector *b);
double     ro_vector_norm(const RO_Vector *v);
RO_Vector* ro_matrix_vec_mult(const RO_Matrix *A, const RO_Vector *v);
void       ro_vector_print(const RO_Vector *v, const char *name);

/* --- Eigenvalue computation --- */
int ro_matrix_eigenvalues(const RO_Matrix *A, double *real, double *imag);

/* =========================================================================
 * L1: Observer Design Method Enumeration
 * ========================================================================= */

/**
 * @brief Design methods for reduced-order observer gain computation.
 *
 * POLE_PLACEMENT_ACKERMANN: Use Ackermann formula on dual system
 * POLE_PLACEMENT_BASS_GURA: Use Bass-Gura transformation approach
 * LQR_OPTIMAL:          Solve Riccati equation for optimal gain
 * BUTTERWORTH_PATTERN:  Place poles in Butterworth filter pattern
 * ITAE_OPTIMAL:         Place poles according to ITAE criterion
 * DOMINANT_POLE:        Place only dominant poles, leave others unchanged
 * MINIMUM_NORM:         Choose gain with minimum Frobenius norm
 */
typedef enum {
    OBSERVER_DESIGN_ACKERMANN = 0,
    OBSERVER_DESIGN_BASS_GURA = 1,
    OBSERVER_DESIGN_LQR_OPTIMAL = 2,
    OBSERVER_DESIGN_BUTTERWORTH = 3,
    OBSERVER_DESIGN_ITAE = 4,
    OBSERVER_DESIGN_DOMINANT_POLE = 5,
    OBSERVER_DESIGN_MINIMUM_NORM = 6,
    OBSERVER_DESIGN_DUALITY = 7
} ObserverDesignMethod;

/* =========================================================================
 * L1: Core Data Structures
 * ========================================================================= */

/**
 * @brief Partition of the state vector into measured and unmeasured components.
 *
 * After applying a similarity transformation T, the system becomes:
 *   [ y_dot ]   [ A11  A12 ] [ y ]   [ B1 ]
 *   [ x2_dot] = [ A21  A22 ] [x2 ] + [ B2 ] u
 *   y = [ I  0 ] [ y; x2 ]
 *
 * where y ∈ R^p are the measured outputs (directly available) and
 * x2 ∈ R^{n-p} are the unmeasured states to be estimated.
 */
typedef struct {
    RO_Matrix *A11;     /**< (p×p) upper-left block of transformed A */
    RO_Matrix *A12;     /**< (p×(n-p)) upper-right block */
    RO_Matrix *A21;     /**< ((n-p)×p) lower-left block */
    RO_Matrix *A22;     /**< ((n-p)×(n-p)) lower-right block */
    RO_Matrix *B1;      /**< (p×m) upper block of transformed B */
    RO_Matrix *B2;      /**< ((n-p)×m) lower block of transformed B */
    RO_Matrix *C1;      /**< (p×p) = I, output matrix for measured part */
    RO_Matrix *C2;      /**< (p×(n-p)) = 0, output matrix for unmeasured part */
    int        n;       /**< Total state dimension */
    int        p;       /**< Number of measured outputs */
    int        m;       /**< Number of inputs */
} StatePartition;

/**
 * @brief Coordinate transformation for separating measured/unmeasured states.
 *
 * Given system (A,B,C) with C having full row rank p, find T such that
 * C T^{-1} = [I_p  0]. Then the transformed system has the output matrix
 * in the desired form for reduced-order observer design.
 */
typedef struct {
    RO_Matrix *T;        /**< (n×n) transformation matrix */
    RO_Matrix *T_inv;    /**< (n×n) inverse transformation */
    RO_Matrix *A_bar;    /**< Transformed A = T A T^{-1} */
    RO_Matrix *B_bar;    /**< Transformed B = T B */
    RO_Matrix *C_bar;    /**< Transformed C = C T^{-1} = [I_p  0] */
    bool       is_valid; /**< Whether the transformation is valid (C full rank) */
} CoordinateTransform;

/**
 * @brief Reduced-order Luenberger observer state.
 *
 * The reduced-order observer is of dimension (n-p). It maintains an
 * internal state z that is transformed to produce the estimate of
 * the unmeasured states. The full state estimate is then reconstructed
 * by combining measured outputs with estimated states.
 */
typedef struct {
    RO_Vector *z;            /**< Observer internal state (dimension n-p) */
    RO_Vector *x_hat;        /**< Full state estimate (dimension n) */
    RO_Vector *x2_hat;       /**< Estimate of unmeasured states (dimension n-p) */
    RO_Vector *y;            /**< Current measured output (dimension p) */
    RO_Matrix *L;            /**< Observer gain matrix ((n-p)×p) */
    RO_Matrix *F;            /**< Observer dynamics matrix F = A22 - L*A12 */
    RO_Matrix *G;            /**< Input-to-z gain: G = B2 - L*B1 */
    RO_Matrix *H;            /**< y-to-z gain: H = A21 - L*A11 + F*L */
    RO_Matrix *T;            /**< Reconstruction matrix (full state from [y;x2]) */
    RO_Matrix *T_inv;        /**< Inverse reconstruction matrix */
    StatePartition *sys;     /**< System partition */
    int     n;               /**< Full state dimension */
    int     p;               /**< Number of outputs (measured states) */
    int     n_minus_p;       /**< Reduced observer order = n - p */
    double  dt;              /**< Sampling time (0 for continuous-time) */
    bool    is_discrete;     /**< Whether this is a discrete-time observer */
    bool    is_initialized;  /**< Whether observer has been initialized */
} ReducedObserver;

/**
 * @brief Configuration for reduced-order observer design.
 */
typedef struct {
    ObserverDesignMethod method;   /**< Gain design method */
    double              *poles;    /**< Desired observer poles (n-p of them) */
    int                  num_poles;/**< Number of desired poles = n-p */
    double               Q_ratio;  /**< Q/R ratio for LQR-based design */
    double               alpha;    /**< Decay rate factor for Butterworth/ITAE */
    double               ts;       /**< Desired settling time */
    double               damping;  /**< Desired damping ratio */
    bool                 use_output_derivative; /**< Use dy/dt in observer */
    double               dt;       /**< Sampling time (for discrete-time designs) */
    bool                 discrete;  /**< Design discrete-time observer */
} ReducedObserverConfig;

/**
 * @brief Error dynamics system for the reduced-order observer.
 *
 * The estimation error e = x2 - x2_hat evolves according to:
 *   de/dt = (A22 - L*A12) * e
 *
 * If (A22, A12) is observable (equivalent to original system observability),
 * the error dynamics can be made exponentially stable via proper choice of L.
 */
typedef struct {
    RO_Matrix *A_err;     /**< Error dynamics matrix A22 - L*A12 */
    RO_Matrix *eigenvalues_real;  /**< Real parts of error poles */
    RO_Matrix *eigenvalues_imag;  /**< Imaginary parts of error poles */
    double     max_eigenvalue_real; /**< Dominant eigenvalue real part (stability) */
    double     convergence_rate;   /**< Minimum decay rate = -max(Re(λ)) */
    double     settling_time_5;    /**< 5% settling time = 3/|max_eigenvalue_real| */
    double     damping_min;        /**< Minimum damping ratio among poles */
    RO_Matrix *P_lyapunov;  /**< Lyapunov matrix: A_err'*P + P*A_err = -Q */
    bool       is_stable;    /**< All eigenvalues have negative real parts */
} ErrorDynamics;

/**
 * @brief Result of pole placement for reduced-order observer.
 */
typedef struct {
    RO_Matrix *L;            /**< Observer gain matrix */
    RO_Matrix *A_err;        /**< Error dynamics matrix */
    double    *poles_real;   /**< Achieved pole real parts */
    double    *poles_imag;   /**< Achieved pole imaginary parts */
    int        num_poles;    /**< Number of poles */
    double     condition_number; /**< Condition number of eigenvector matrix */
    bool       success;      /**< Whether design was successful */
    const char *error_msg;   /**< Error description if failed */
} ObserverGainResult;

/**
 * @brief Performance metrics for reduced-order observer.
 */
typedef struct {
    double steady_state_error;     /**< Norm of steady-state estimation error */
    double max_transient_error;    /**< Maximum transient estimation error norm */
    double settling_time_2;        /**< 2% settling time */
    double settling_time_5;        /**< 5% settling time */
    double overshoot_percent;      /**< Percent overshoot in error norm */
    double rise_time;              /**< 10-90% rise time */
    double ise;                    /**< Integral of squared error */
    double iae;                    /**< Integral of absolute error */
    double itae;                   /**< Integral of time-weighted absolute error */
    int    samples_to_converge;    /**< Discrete-time steps to convergence */
} ObserverPerformance;

/**
 * @brief State-space system representation.
 */
typedef struct {
    RO_Matrix *A;     /**< (n×n) system matrix */
    RO_Matrix *B;     /**< (n×m) input matrix */
    RO_Matrix *C;     /**< (p×n) output matrix */
    RO_Matrix *D;     /**< (p×m) feedthrough matrix (often 0) */
    int        n;     /**< State dimension */
    int        m;     /**< Input dimension */
    int        p;     /**< Output dimension */
} ROSystem;

/* =========================================================================
 * L2: Observability and Detectability Tests
 * ========================================================================= */

/**
 * @brief Compute the observability matrix O = [C; CA; CA^2; ...; CA^{n-1}].
 *
 * The pair (A,C) is observable iff rank(O) = n (Kalman rank condition).
 * For reduced-order observer, we also need the sub-pair (A22, A12) to
 * be observable, which is guaranteed if (A,C) is observable.
 */
RO_Matrix* ro_observability_matrix(const RO_Matrix *A, const RO_Matrix *C);

/**
 * @brief Test if (A,C) is observable via Kalman rank condition.
 */
bool ro_is_observable(const RO_Matrix *A, const RO_Matrix *C);

/**
 * @brief Test if (A,C) is detectable (all unobservable modes are stable).
 *
 * Uses PBH test: rank([λI - A; C]) = n for all λ with Re(λ) ≥ 0.
 */
bool ro_is_detectable(const RO_Matrix *A, const RO_Matrix *C);

/**
 * @brief Compute observability Gramian W_o = ∫_0^∞ e^(A't) C' C e^(At) dt.
 *
 * Solves Lyapunov equation: A'*W_o + W_o*A + C'*C = 0.
 * Valid only for stable A.
 */
RO_Matrix* ro_observability_gramian(const RO_Matrix *A, const RO_Matrix *C);

/**
 * @brief Compute the observability index (smallest k such that
 * [C; CA; ...; CA^{k-1}] has rank n).
 */
int ro_observability_index(const RO_Matrix *A, const RO_Matrix *C);

/* =========================================================================
 * L4: PBH Eigenvector Test for Observability
 * ========================================================================= */

/**
 * @brief PBH eigenvector test: The pair (A,C) is observable iff there is
 * no nonzero vector v such that A*v = λ*v and C*v = 0.
 *
 * Returns true if (A,C) passes PBH test (i.e., is observable).
 */
bool ro_pbh_observability_test(const RO_Matrix *A, const RO_Matrix *C);

/**
 * @brief PBH test for the reduced subsystem (A22, A12).
 * Checks that no eigenvector of A22 lies in nullspace of A12.
 */
bool ro_pbh_reduced_observability_test(const StatePartition *sys);

#endif /* MINI_REDUCED_OBSERVER_TYPES_H */
