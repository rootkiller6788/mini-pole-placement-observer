#ifndef SYSTEM_DEFS_H
#define SYSTEM_DEFS_H
#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Generic real matrix dimensions */
typedef struct {
    int rows;
    int cols;
} mat_dim_t;

/** 2x2 block matrix structure for partitioned computations */
typedef struct {
    double *A11; double *A12;
    double *A21; double *A22;
    int n1; int n2;
} block_matrix_t;

/** QR decomposition result */
typedef struct {
    double *Q;      /**< orthogonal matrix, m x m */
    double *R;      /**< upper triangular, m x n */
    int m; int n;
} qr_decomp_t;

/** SVD result (compact) */
typedef struct {
    double *U;      /**< left singular vectors */
    double *S;      /**< singular values, length min(m,n) */
    double *Vt;     /**< right singular vectors (transposed) */
    int m; int n;
    double effective_rank;
} svd_result_t;

/** Companion matrix form */
typedef struct {
    double *companion;  /**< n x n companion matrix */
    double *coeff;      /**< characteristic poly coeffs */
    int n;
} companion_form_t;

/** Discrete-time system representation */
typedef struct {
    double *Ad;     /**< discrete A matrix, n x n */
    double *Bd;     /**< discrete B matrix, n x 1 */
    double *Cd;     /**< discrete C matrix, 1 x n */
    double Dd;      /**< discrete D scalar */
    double Ts;      /**< sampling period */
    int n;          /**< state dimension */
} discrete_system_t;

/** System transformation record */
typedef struct {
    double *T;      /**< transformation matrix */
    double *Tinv;   /**< inverse transformation */
    double *A_trans; /**< transformed A */
    double *B_trans; /**< transformed B */
    int n;
    double cond_T;  /**< condition number of T */
} similarity_transform_t;

/** DC motor parameters (canonical system) */
typedef struct {
    double R;       /**< armature resistance (Ohm) */
    double L;       /**< armature inductance (H) */
    double Kb;      /**< back-EMF constant (V*s/rad) */
    double Kt;      /**< torque constant (N*m/A) */
    double J;       /**< rotor inertia (kg*m^2) */
    double Bm;      /**< viscous friction (N*m*s/rad) */
} dc_motor_params_t;

/** Inverted pendulum parameters (canonical system) */
typedef struct {
    double M;       /**< cart mass (kg) */
    double m;       /**< pendulum mass (kg) */
    double l;       /**< pendulum length (m) */
    double I;       /**< pendulum inertia (kg*m^2) */
    double b;       /**< cart friction (N*s/m) */
    double g;       /**< gravity (m/s^2) */
} inv_pendulum_params_t;

/** Mass-spring-damper parameters (canonical system) */
typedef struct {
    double m;       /**< mass (kg) */
    double k;       /**< spring constant (N/m) */
    double c;       /**< damping coefficient (N*s/m) */
} mass_spring_params_t;

/** Initialization helpers */
discrete_system_t     discrete_system_alloc(int n, double Ts);
block_matrix_t        block_matrix_alloc(int n1, int n2);
qr_decomp_t           qr_decomp_alloc(int m, int n);
svd_result_t          svd_result_alloc(int m, int n);
companion_form_t      companion_form_alloc(int n);
similarity_transform_t similarity_transform_alloc(int n);

void discrete_system_free(discrete_system_t *ds);
void block_matrix_free(block_matrix_t *bm);
void qr_decomp_free(qr_decomp_t *qr);
void svd_result_free(svd_result_t *svd);
void companion_form_free(companion_form_t *cf);
void similarity_transform_free(similarity_transform_t *st);

#ifdef __cplusplus
}
#endif
#endif
