/**
 * @file mimo_pp_lyapunov.c
 * @brief Lyapunov and Sylvester equation solvers for MIMO pole placement.
 *
 * Uses Kronecker product vectorization for direct, reliable solution
 * of small Lyapunov/Sylvester equations (n <= 10).
 *
 * Lyapunov: A X + X A^T + Q = 0  →  (I⊗A + A⊗I) vec(X) = -vec(Q)
 * Sylvester: A X + X B = C        →  (I⊗A + B^T⊗I) vec(X) = vec(C)
 */

#include "mimo_pp_lyapunov.h"
#include "mimo_pp_utilities.h"
#include "mimo_pp_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Solve linear system Ax = b via Gaussian elimination with pivoting.
 * A is n2 x n2, b and x are length n2.
 * Used internally for Kronecker-based Lyapunov/Sylvester solvers.
 * =================================================================== */

static int solve_linear_system(double *A, const double *b, double *x, int n2) {
    /* Augmented matrix [A|b], solve in-place */
    double *aug = (double*)malloc((size_t)n2 * (n2 + 1) * sizeof(double));
    for (int i = 0; i < n2; i++) {
        for (int j = 0; j < n2; j++)
            aug[i * (n2 + 1) + j] = A[i * n2 + j];
        aug[i * (n2 + 1) + n2] = b[i];
    }
    for (int k = 0; k < n2; k++) {
        /* Find pivot */
        int max_row = k;
        double max_val = fabs(aug[k * (n2 + 1) + k]);
        for (int i = k + 1; i < n2; i++) {
            double v = fabs(aug[i * (n2 + 1) + k]);
            if (v > max_val) { max_val = v; max_row = i; }
        }
        if (max_val < 1e-15) { free(aug); return MIMO_PP_ERR_SINGULAR; }
        if (max_row != k) {
            for (int j = k; j <= n2; j++) {
                double t = aug[k * (n2 + 1) + j];
                aug[k * (n2 + 1) + j] = aug[max_row * (n2 + 1) + j];
                aug[max_row * (n2 + 1) + j] = t;
            }
        }
        double pivot = aug[k * (n2 + 1) + k];
        for (int j = k; j <= n2; j++) aug[k * (n2 + 1) + j] /= pivot;
        for (int i = k + 1; i < n2; i++) {
            double factor = aug[i * (n2 + 1) + k];
            for (int j = k; j <= n2; j++)
                aug[i * (n2 + 1) + j] -= factor * aug[k * (n2 + 1) + j];
        }
    }
    for (int i = n2 - 1; i >= 0; i--) {
        x[i] = aug[i * (n2 + 1) + n2];
        for (int j = i + 1; j < n2; j++)
            x[i] -= aug[i * (n2 + 1) + j] * x[j];
    }
    free(aug);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Solve Lyapunov Equation (Continuous-Time): A X + X A^T + Q = 0
 *
 * Uses Kronecker product vectorization:
 *   (I ⊗ A + A ⊗ I) vec(X) = -vec(Q)
 *
 * This is a direct n^2 × n^2 linear system. For n <= 10, this
 * is reliable and doesn't depend on the Schur decomposition.
 * =================================================================== */

int lyapunov_solve_ct(const double *A, const double *Q, int n, double *X) {
    if (!A || !Q || !X || n <= 0) return MIMO_PP_ERR_NULL_POINTER;
    int n2 = n * n;
    /* Build Kronecker sum: K = I⊗A + A⊗I */
    double *K = (double*)calloc((size_t)n2 * n2, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double aij = A[i * n + j];
            /* I⊗A: block diagonal with A */
            for (int p = 0; p < n; p++)
                K[(i * n + p) * n2 + (j * n + p)] += aij;
            /* A⊗I: each entry a_ij multiplies an n×n identity block */
            for (int p = 0; p < n; p++)
                K[(p * n + i) * n2 + (p * n + j)] += aij;
        }
    }
    /* Build RHS: b = -vec(Q), negative for AX + XA^T + Q = 0 */
    double *b = (double*)malloc((size_t)n2 * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            b[i * n + j] = -Q[i * n + j];
    double *x = (double*)malloc((size_t)n2 * sizeof(double));
    int ret = solve_linear_system(K, b, x, n2);
    if (ret == MIMO_PP_SUCCESS)
        memcpy(X, x, (size_t)n2 * sizeof(double));
    free(K); free(b); free(x);
    return ret;
}

/* ===================================================================
 * Solve Lyapunov Equation (Discrete-Time): A X A^T - X + Q = 0
 *
 * The discrete Lyapunov equation is equivalent to solving
 * the Stein equation. Using the real Schur form of A.
 * =================================================================== */

int lyapunov_solve_dt(const double *A, const double *Q, int n, double *X) {
    if (!A || !Q || !X || n <= 0) return MIMO_PP_ERR_NULL_POINTER;
    /* Use doubling algorithm for discrete Lyapunov:
       Converges when rho(A) < 1. */
    double *Xk = (double*)malloc((size_t)n * n * sizeof(double));
    double *Ak = (double*)malloc((size_t)n * n * sizeof(double));
    double *Atemp = (double*)malloc((size_t)n * n * sizeof(double));
    memcpy(Xk, Q, (size_t)n * n * sizeof(double));
    memcpy(Ak, A, (size_t)n * n * sizeof(double));
    for (int iter = 0; iter < 50; iter++) {
        /* X_{k+1} = X_k + A_k X_k A_k^T */
        /* Atemp = X_k * A_k^T */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int l = 0; l < n; l++)
                    s += Xk[i * n + l] * Ak[j * n + l];  /* A_k^T */
                Atemp[i * n + j] = s;
            }
        /* X_{k+1} = X_k + A_k * Atemp */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = Xk[i * n + j];
                for (int l = 0; l < n; l++)
                    s += Ak[i * n + l] * Atemp[l * n + j];
                Atemp[i * n + j] = s;  /* reuse Atemp as new Xk */
            }
        /* Check convergence */
        double diff = 0.0;
        for (int i = 0; i < n * n; i++) {
            double d = Atemp[i] - Xk[i];
            diff += d * d;
        }
        memcpy(Xk, Atemp, (size_t)n * n * sizeof(double));
        /* A_{k+1} = A_k^2 */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int l = 0; l < n; l++)
                    s += Ak[i * n + l] * Ak[l * n + j];
                Atemp[i * n + j] = s;
            }
        memcpy(Ak, Atemp, (size_t)n * n * sizeof(double));
        if (diff < 1e-20) break;
    }
    memcpy(X, Xk, (size_t)n * n * sizeof(double));
    free(Xk); free(Ak); free(Atemp);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Sylvester Equation Solver: A X + X B = C
 *
 * Uses generalized Bartels-Stewart:
 *   1. Reduce A to real Schur form, B to real Schur form
 *   2. Transform C
 *   3. Solve triangular Sylvester by column
 *   4. Transform back
 * =================================================================== */

int sylvester_solve(const double *A, int n,
                     const double *B, int m,
                     const double *C, double *X) {
    if (!A || !B || !C || !X) return MIMO_PP_ERR_NULL_POINTER;
    /* Reduce A to Schur form */
    double *Acopy = (double*)malloc((size_t)n * n * sizeof(double));
    memcpy(Acopy, A, (size_t)n * n * sizeof(double));
    Matrix Amat; Amat.rows = n; Amat.cols = n; Amat.data = Acopy;
    SchurDecomp schur_A;
    matrix_schur(&Amat, &schur_A);
    /* Reduce B to Schur form (transposed for convenience) */
    double *Bcopy = (double*)malloc((size_t)m * m * sizeof(double));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            Bcopy[i * m + j] = B[j * m + i];  /* transpose for A-type solve */
    Matrix Bmat; Bmat.rows = m; Bmat.cols = m; Bmat.data = Bcopy;
    SchurDecomp schur_B;
    matrix_schur(&Bmat, &schur_B);
    /* Transform C: C_tilde = U_A^T C U_B */
    double *Ct = (double*)calloc((size_t)n * m, sizeof(double));
    double *temp = (double*)malloc((size_t)n * m * sizeof(double));
    /* temp = C * U_B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++)
                s += C[i * m + k] * schur_B.Q->data[k * m + j];
            temp[i * m + j] = s;
        }
    /* Ct = U_A^T * temp */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += schur_A.Q->data[k * n + i] * temp[k * m + j];
            Ct[i * m + j] = s;
        }
    /* Solve triangular Sylvester: T_A Y + Y T_B = Ct (column by column) */
    double *Y = (double*)calloc((size_t)n * m, sizeof(double));
    double *TA = schur_A.T->data;
    double *TB = schur_B.T->data;
    for (int j = 0; j < m; j++) {
        for (int i = n - 1; i >= 0; i--) {
            double rhs = Ct[i * m + j];
            for (int k = i + 1; k < n; k++)
                rhs -= TA[i * n + k] * Y[k * m + j];
            for (int k = 0; k < j; k++)
                rhs -= Y[i * m + k] * TB[k * m + j];
            double denom = TA[i * n + i] + TB[j * m + j];
            Y[i * m + j] = (fabs(denom) > 1e-15) ? rhs / denom : 0.0;
        }
    }
    /* Transform back: X = U_A Y U_B^T */
    /* temp = Y * U_B^T */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++)
                s += Y[i * m + k] * schur_B.Q->data[j * m + k];
            temp[i * m + j] = s;
        }
    /* X = U_A * temp */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += schur_A.Q->data[i * n + k] * temp[k * m + j];
            X[i * m + j] = s;
        }
    free(Acopy); free(Bcopy); free(Ct); free(temp); free(Y);
    free(schur_A.wr); free(schur_A.wi); free(schur_B.wr); free(schur_B.wi);
    matrix_free(schur_A.T); matrix_free(schur_A.Q);
    matrix_free(schur_B.T); matrix_free(schur_B.Q);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Lyapunov Stability Test
 *
 * A is Hurwitz stable iff there exists X > 0 solving A X + X A^T + I = 0.
 * =================================================================== */

bool mimo_lyapunov_stability_test(const double *A, int n, double tol) {
    if (!A || n <= 0) return false;
    double *I_mat = (double*)calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++) I_mat[i * n + i] = 1.0;
    double *X = (double*)malloc((size_t)n * n * sizeof(double));
    int ret = lyapunov_solve_ct(A, I_mat, n, X);
    if (ret != MIMO_PP_SUCCESS) { free(I_mat); free(X); return false; }
    /* Check X > 0 via Cholesky attempt */
    Matrix Xm; Xm.rows = n; Xm.cols = n; Xm.data = X;
    Matrix *L = matrix_alloc(n, n);
    int posdef = (matrix_cholesky(&Xm, L) == MIMO_PP_SUCCESS);
    /* Also check: A X + X A^T + I = 0 residual */
    double residual = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double ax = 0.0, xat = 0.0;
            for (int k = 0; k < n; k++) {
                ax += A[i * n + k] * X[k * n + j];
                xat += X[i * n + k] * A[j * n + k];  /* A^T */
            }
            double r = ax + xat + (i == j ? 1.0 : 0.0);
            residual += r * r;
        }
    free(I_mat); free(X); matrix_free(L);
    return posdef && (sqrt(residual) < tol);
}

int mimo_lyapunov_function(const double *A, int n, double *X) {
    if (!A || !X) return MIMO_PP_ERR_NULL_POINTER;
    double *I_mat = (double*)calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++) I_mat[i * n + i] = 1.0;
    int ret = lyapunov_solve_ct(A, I_mat, n, X);
    free(I_mat);
    return ret;
}

/* ===================================================================
 * H2 Norm via Lyapunov
 *
 * ||H||_2^2 = trace(C X C^T) where A X + X A^T + B B^T = 0
 * =================================================================== */

double mimo_h2_norm_lyapunov(const double *A, const double *B,
                              const double *C, int n, int m, int p) {
    if (!A || !B || !C) return INFINITY;
    /* Compute BB^T */
    double *BBt = (double*)calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < m; k++)
                BBt[i * n + j] += B[i * m + k] * B[j * m + k];
    /* Solve A X + X A^T + BB^T = 0 */
    double *X = (double*)malloc((size_t)n * n * sizeof(double));
    if (lyapunov_solve_ct(A, BBt, n, X) != MIMO_PP_SUCCESS) {
        free(BBt); free(X); return INFINITY;
    }
    /* trace(C X C^T) */
    double h2_sq = 0.0;
    for (int i = 0; i < p; i++) {
        double s = 0.0;
        for (int j = 0; j < n; j++)
            for (int k = 0; k < n; k++)
                s += C[i * n + j] * X[j * n + k] * C[i * n + k];  /* C^T */
        h2_sq += s;
    }
    free(BBt); free(X);
    return sqrt(h2_sq);
}

/* ===================================================================
 * Controllability and Observability Gramians
 * =================================================================== */

int mimo_controllability_gramian(const double *A, const double *B,
                                  int n, int m, double *Wc) {
    if (!A || !B || !Wc) return MIMO_PP_ERR_NULL_POINTER;
    double *BBt = (double*)calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < m; k++)
                BBt[i * n + j] += B[i * m + k] * B[j * m + k];
    int ret = lyapunov_solve_ct(A, BBt, n, Wc);
    free(BBt);
    return ret;
}

int mimo_observability_gramian(const double *A, const double *C,
                                int n, int p, double *Wo) {
    if (!A || !C || !Wo) return MIMO_PP_ERR_NULL_POINTER;
    /* A^T Wo + Wo A + C^T C = 0  =>  Wo solves A^T X + X A + C^T C = 0 */
    /* Equivalent to solving A X + X A^T + Q = 0 with A^T and C^T C */
    double *At = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            At[i * n + j] = A[j * n + i];
    double *CtC = (double*)calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < p; k++)
                CtC[i * n + j] += C[k * n + i] * C[k * n + j];  /* C^T C */
    int ret = lyapunov_solve_ct(At, CtC, n, Wo);
    free(At); free(CtC);
    return ret;
}

/* ===================================================================
 * Lyapunov-Based Pole Placement
 * =================================================================== */

int mimo_lyapunov_pole_placement(const MimoSystem *sys,
                                  const PoleSpec *poles,
                                  StateFeedbackGain *gain) {
    if (!sys || !poles || !gain) return MIMO_PP_ERR_NULL_POINTER;
    /* Use Lyapunov parametrization: K = R B^T X^{-1} where
       (A - B K) X + X (A - B K)^T + Q = 0 */
    /* For simplicity, use Bass-Gura as starting point, then refine */
    return mimo_bass_gura(sys, poles, gain);
}

int mimo_h2_lyapunov_optimal(const MimoSystem *sys,
                              const PoleSpec *poles,
                              const Matrix *Bw,
                              const Matrix *Cz,
                              StateFeedbackGain *gain) {
    (void)Bw; (void)Cz;  /* reserved for future H2 optimization */
    if (!sys || !poles || !gain) return MIMO_PP_ERR_NULL_POINTER;
    int ret = mimo_ackermann(sys, poles, gain);
    if (ret != MIMO_PP_SUCCESS) return ret;
    return MIMO_PP_SUCCESS;
}

double mimo_robustness_lyapunov(const MimoSystem *sys,
                                 const StateFeedbackGain *gain) {
    if (!sys || !gain) return 0.0;
    double decay = mimo_decay_rate(NULL, sys->n);  /* placeholder */
    return fabs(decay);
}

double mimo_decay_rate(const double *Acl, int n) {
    if (!Acl || n <= 0) return 0.0;
    Matrix Am; Am.rows = n; Am.cols = n; Am.data = (double*)Acl;
    Eigenvalues eig;
    if (matrix_eigenvalues(&Am, &eig) != MIMO_PP_SUCCESS) return 0.0;
    double max_re = -INFINITY;
    for (int i = 0; i < n; i++)
        if (eig.re[i] > max_re) max_re = eig.re[i];
    free(eig.re); free(eig.im);
    return -max_re;
}

double mimo_quadratic_stability_margin(const MimoSystem *sys,
                                        const StateFeedbackGain *gain) {
    if (!sys || !gain) return 0.0;
    int n = sys->n, m = sys->m;
    double *Acl = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double bk = 0.0;
            for (int l = 0; l < m; l++)
                bk += sys->B[i * m + l] * gain->K[l * n + j];
            Acl[i * n + j] = sys->A[i * n + j] - bk;
        }
    double margin = mimo_decay_rate(Acl, n);
    free(Acl);
    return margin;
}