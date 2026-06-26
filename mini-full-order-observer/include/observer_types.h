/**
 * @file observer_types.h
 * @brief Core data types and observability definitions for full-order observers
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Matrix, Vector, Complex types; State-space system; Full-order observer struct
 *   L2: Observability definition, detectability, observer error concept
 *   L3: Observability matrix, PBH test, Kalman observable decomposition
 *   L4: Dual Wonham theorem (observer pole placement statement)
 *   L5: Leverrier-Faddeev, LU decomposition, eigenvalue computation
 *
 * Reference: Luenberger (1964, 1971), Kailath (1980), Ogata (2010), Chen (2012)
 */

#ifndef MINI_FOO_OBSERVER_TYPES_H
#define MINI_FOO_OBSERVER_TYPES_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define _USE_MATH_DEFINES
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Matrix and Vector Data Types
 * ========================================================================= */

typedef struct {
    int     rows;
    int     cols;
    double *data;
    int     owns_data;
} Matrix;

typedef struct {
    int     size;
    double *data;
    int     owns_data;
} Vector;

typedef struct {
    double real;
    double imag;
} Complex;

/* =========================================================================
 * L1: Full-Order Observer Definition (Luenberger, 1964)
 * ========================================================================= */

/**
 * @brief Full-order Luenberger observer for LTI system xdot = A x + B u, y = C x.
 *
 * Observer dynamics:
 *   xhat_dot = A xhat + B u + L (y - C xhat)
 *            = (A - L C) xhat + B u + L y
 *
 * Estimation error e = x - xhat satisfies autonomous dynamics:
 *   edot = (A - L C) e
 *
 * The observer has dimension n (same as plant), hence "full-order".
 * Contrast with reduced-order observers of dimension n-p.
 *
 * L4 Theorem (Dual Wonham): If (A, C) is observable, L can place
 * eigenvalues of (A - L C) at any desired symmetric set in the complex plane.
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    Matrix *L;
    Matrix *A_obs;
    int     n;
    int     m;
    int     p;
} FullOrderObserver;

/**
 * @brief Runtime observer state during simulation.
 */
typedef struct {
    Vector *x_hat;
    Vector *y_hat;
    Vector *residual;
    Vector *x_err;
    double  t;
} ObserverState;

/**
 * @brief Linear system description for observer design.
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    int     n;
    int     m;
    int     p;
} LinearSystem;

/* =========================================================================
 * L1: Lifecycle
 * ========================================================================= */

LinearSystem *linear_system_create(int n, int m, int p);
void linear_system_free(LinearSystem *sys);
int linear_system_set_matrices(LinearSystem *sys,
                                const double *A_data, const double *B_data,
                                const double *C_data);

FullOrderObserver *full_observer_create(int n, int m, int p);
void full_observer_free(FullOrderObserver *obs);
int full_observer_set_system(FullOrderObserver *obs,
                              const double *A_data, const double *B_data,
                              const double *C_data);
int full_observer_compute_error_dynamics(FullOrderObserver *obs);

ObserverState *observer_state_create(int n, int p);
void observer_state_free(ObserverState *st);
void observer_state_reset(ObserverState *st);
int observer_state_update_estimate(ObserverState *st,
                                    const FullOrderObserver *obs,
                                    const Vector *y_measured);

/* =========================================================================
 * L1: Matrix Lifecycle
 * ========================================================================= */

Matrix *matrix_create(int rows, int cols);
Matrix *matrix_create_from_data(int rows, int cols, double *data, int owns);
Matrix *matrix_create_copy(const Matrix *m);
Matrix *matrix_create_identity(int n);
Matrix *matrix_create_zero(int n);
void matrix_free(Matrix *m);

double matrix_get(const Matrix *m, int row, int col);
void matrix_set(Matrix *m, int row, int col, double value);
int matrix_is_square(const Matrix *m);
int matrix_is_symmetric(const Matrix *m, double tol);
int matrix_rows(const Matrix *m);
int matrix_cols(const Matrix *m);
void matrix_fill(Matrix *m, double value);
Matrix *matrix_submatrix(const Matrix *m, int r0, int c0, int rows, int cols);

/* =========================================================================
 * L1: Matrix Arithmetic
 * ========================================================================= */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_subtract(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_scale(const Matrix *A, double alpha, Matrix *C);
int matrix_transpose(const Matrix *A, Matrix *C);
int matrix_transpose_inplace(Matrix *A);
double matrix_trace(const Matrix *A);
double matrix_determinant(Matrix *A);

/* =========================================================================
 * L1: Matrix Norms
 * ========================================================================= */

double matrix_norm_frobenius(const Matrix *A);
double matrix_norm_inf(const Matrix *A);
double matrix_norm_1(const Matrix *A);
double matrix_cond_estimate(const Matrix *A);

/* =========================================================================
 * L5: Linear System Solver — LU Decomposition
 * ========================================================================= */

int matrix_solve(Matrix *A, Vector *b, Vector *x);
int matrix_inverse(Matrix *A, Matrix *Ainv);
int matrix_lu_decomposition(Matrix *A, int *pivots);
int matrix_lu_solve(const Matrix *LU, const int *pivots, Vector *b);
int matrix_vector_multiply(const Matrix *A, const Vector *x, Vector *y);
int matrix_vector_multiply_transpose(const Matrix *A, const Vector *x, Vector *y);

/* =========================================================================
 * L5: Characteristic Polynomial and Polynomial Evaluation
 * ========================================================================= */

int matrix_charpoly(Matrix *A, double *coeffs);
int matrix_poly_eval(const Matrix *A, const double *coeffs, int deg, Matrix *result);
int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C);
Vector *matrix_vectorize(const Matrix *A);
Matrix *matrix_unvectorize(const Vector *v, int rows, int cols);

/* =========================================================================
 * L1: Vector Lifecycle
 * ========================================================================= */

Vector *vector_create(int size);
Vector *vector_create_from_data(int size, double *data, int owns);
Vector *vector_create_copy(const Vector *v);
Vector *vector_create_constant(int size, double value);
Vector *vector_create_from_array(const double *arr, int size);
Vector *vector_create_linspace(double start, double end, int n);
void vector_free(Vector *v);

double vector_get(const Vector *v, int idx);
void vector_set(Vector *v, int idx, double value);

/* =========================================================================
 * L1/L3: Vector Operations
 * ========================================================================= */

int vector_add(const Vector *u, const Vector *v, Vector *w);
int vector_subtract(const Vector *u, const Vector *v, Vector *w);
void vector_scale_inplace(Vector *v, double alpha);
int vector_scale(const Vector *u, double alpha, Vector *w);
int vector_linear_combination(double alpha, const Vector *u,
                               double beta,  const Vector *v, Vector *w);
double vector_dot(const Vector *u, const Vector *v);
double vector_norm_l2(const Vector *v);
double vector_norm_inf(const Vector *v);
double vector_norm_l1(const Vector *v);
int vector_normalize(Vector *v);
int vector_abs(const Vector *v, Vector *w);
int vector_max_elementwise(const Vector *u, const Vector *v, Vector *w);
int vector_argmax_abs(const Vector *v);
void vector_minmax(const Vector *v, double *vmin, double *vmax);
int vector_copy(const Vector *src, Vector *dst);
void vector_fill(Vector *v, double value);
void vector_zero(Vector *v);
void vector_print(const Vector *v, const char *label);
int vector_equal(const Vector *u, const Vector *v, double tol);
int vector_size(const Vector *v);
Vector *vector_subvector(const Vector *v, int start, int end);
Vector *vector_concatenate(const Vector *u, const Vector *v);

/* =========================================================================
 * L1: Printing and Comparison
 * ========================================================================= */

void matrix_print(const Matrix *m, const char *label);
void matrix_fprint(FILE *fp, const Matrix *m, const char *label);
int matrix_equal(const Matrix *A, const Matrix *B, double tol);

/* =========================================================================
 * L5: Eigenvalue Computation
 * ========================================================================= */

typedef struct {
    int      n;
    Complex *values;
} EigenResult;

void eigen_result_free(EigenResult *er);
EigenResult *eigen_compute(Matrix *A);
EigenResult *eigen_compute_symmetric(Matrix *A);
int eigen_power_iteration(const Matrix *A, int max_iter, double tol,
                           double *lambda, Vector *v);
int eigen_inverse_iteration(const Matrix *A, double sigma, int max_iter,
                             double tol, double *lambda, Vector *v);
int eigen_rayleigh_iteration(const Matrix *A, int max_iter, double tol,
                              double *lambda, Vector *v);

/* =========================================================================
 * L4: Gershgorin Circle Theorem
 * ========================================================================= */

void eigen_gershgorin_disks(const Matrix *A, Vector *centers, Vector *radii);
double eigen_spectral_radius_bound(const Matrix *A);

/* =========================================================================
 * L4: Stability Tests
 * ========================================================================= */

int eigen_is_hurwitz(const Matrix *A, double tol);
int eigen_is_schur(const Matrix *A, double tol);
double eigen_spectral_abscissa(const Matrix *A);
double eigen_spectral_radius(const Matrix *A);
int eigen_find_most_unstable(const Matrix *A);
void eigen_sort_by_real_part(EigenResult *er);
void eigen_sort_by_magnitude(EigenResult *er);
void eigen_print(const EigenResult *er, const char *label);
int eigen_count_stable(const EigenResult *er, double tol);
int eigen_count_schur_stable(const EigenResult *er, double tol);
int eigen_verify_poles(const Complex *desired, int n_desired,
                        const EigenResult *computed, double tol);
int eigen_compute_eigenvectors(const Matrix *A, const EigenResult *er, Matrix *V);

/* =========================================================================
 * L2: Observability — Core for Observer Existence
 * ========================================================================= */

/**
 * @brief Build observability matrix O = [C; CA; CA^2; ...; CA^{n-1}].
 * Size: np x n.  Complexity: O(p * n^2).
 */
int observability_matrix(const Matrix *A, const Matrix *C, Matrix *O);

/**
 * @brief Test full observability (rank(O) == n).
 * @return 1 if observable, 0 if not, -1 on error
 */
int is_observable(const Matrix *A, const Matrix *C, double tol);

/**
 * @brief Test detectability via PBH eigenvector test.
 * Detectable iff all unstable eigenvalues satisfy PBH rank condition.
 * @return 1 if detectable, 0 if not, -1 on error
 */
int is_detectable(const Matrix *A, const Matrix *C, double tol);

/**
 * @brief Compute observability Gramian W_o satisfying A^T W_o + W_o A + C^T C = 0.
 * For stable A, W_o quantifies the "observability energy" of each state.
 * Complexity: O(n^3 * iter) via Lyapunov iteration.
 */
int observability_gramian(const Matrix *A, const Matrix *C, Matrix *W_o);

/**
 * @brief Compute observability indices (Kronecker invariants).
 * @param indices Output array of length p, sum = n if observable.
 * @return Total sum of indices.
 */
int observability_indices(const Matrix *A, const Matrix *C, int *indices);

/**
 * @brief Transform to observable canonical form.
 * @param A_o Output: observer canonical A matrix
 * @param C_o Output: observer canonical C matrix = [I_p 0]
 * @param T   Output: similarity transformation matrix
 */
int observable_canonical_form(const Matrix *A, const Matrix *C,
                               Matrix *A_o, Matrix *C_o, Matrix *T);

/**
 * @brief Compute the unobservable subspace dimension via Kalman decomposition.
 * @return Dimension of unobservable subspace (0 = fully observable).
 */
int unobservable_subspace_dimension(const Matrix *A, const Matrix *C, double tol);

/**
 * @brief PBH test at a specific eigenvalue: rank([lambda*I - A; C]) == n ?
 * @return 1 if full rank, 0 if rank deficient, -1 on error
 */
int pbh_observability_test(const Matrix *A, const Matrix *C,
                            Complex lambda, double tol);

#ifdef __cplusplus
}
#endif

#endif /* MINI_FOO_OBSERVER_TYPES_H */
