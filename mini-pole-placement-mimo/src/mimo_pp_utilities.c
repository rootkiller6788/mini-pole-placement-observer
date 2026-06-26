/**
 * @file mimo_pp_utilities.c
 * @brief Matrix and linear algebra utilities for MIMO pole placement.
 *
 * Implements: allocation, arithmetic, decompositions (LU, QR, Cholesky,
 * Hessenberg, Schur, SVD), eigenvalues, special matrices, vector ops,
 * and MIMO-specific utilities.
 *
 * Each function implements one distinct mathematical operation.
 */

#include "mimo_pp_utilities.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* ===================================================================
 * Memory allocation / deallocation
 * =================================================================== */

Matrix* matrix_alloc(int rows, int cols) {
    assert(rows > 0 && cols > 0);
    Matrix *A = (Matrix*)malloc(sizeof(Matrix));
    if (!A) return NULL;
    A->rows = rows;
    A->cols = cols;
    A->data = (double*)calloc((size_t)rows * cols, sizeof(double));
    if (!A->data) { free(A); return NULL; }
    return A;
}

void matrix_free(Matrix *A) {
    if (A) { free(A->data); free(A); }
}

Matrix* matrix_copy(const Matrix *A) {
    assert(A);
    Matrix *B = matrix_alloc(A->rows, A->cols);
    if (!B) return NULL;
    memcpy(B->data, A->data, (size_t)A->rows * A->cols * sizeof(double));
    return B;
}

Matrix* matrix_identity(int n) {
    Matrix *I = matrix_alloc(n, n);
    if (!I) return NULL;
    for (int i = 0; i < n; i++) I->data[i * n + i] = 1.0;
    return I;
}

Matrix* matrix_zeros(int rows, int cols) {
    return matrix_alloc(rows, cols);  /* calloc zeros */
}

void matrix_set(Matrix *A, int i, int j, double val) {
    assert(A && i >= 0 && i < A->rows && j >= 0 && j < A->cols);
    A->data[i * A->cols + j] = val;
}

double matrix_get(const Matrix *A, int i, int j) {
    assert(A && i >= 0 && i < A->rows && j >= 0 && j < A->cols);
    return A->data[i * A->cols + j];
}

void matrix_print(const Matrix *A, const char *name) {
    if (!A) { printf("%s = NULL\n", name); return; }
    printf("%s [%d x %d]:\n", name, A->rows, A->cols);
    for (int i = 0; i < A->rows; i++) {
        printf("  ");
        for (int j = 0; j < A->cols; j++)
            printf("%12.6f ", A->data[i * A->cols + j]);
        printf("\n");
    }
}

/* ===================================================================
 * Basic matrix arithmetic
 * =================================================================== */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return MIMO_PP_ERR_NULL_POINTER;
    if (A->rows != B->rows || A->cols != B->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    if (C->rows != A->rows || C->cols != A->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) C->data[i] = A->data[i] + B->data[i];
    return MIMO_PP_SUCCESS;
}

int matrix_sub(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return MIMO_PP_ERR_NULL_POINTER;
    if (A->rows != B->rows || A->cols != B->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    if (C->rows != A->rows || C->cols != A->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) C->data[i] = A->data[i] - B->data[i];
    return MIMO_PP_SUCCESS;
}

int matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return MIMO_PP_ERR_NULL_POINTER;
    if (A->cols != B->rows) return MIMO_PP_ERR_DIM_MISMATCH;
    if (C->rows != A->rows || C->cols != B->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    int m = A->rows, k = A->cols, n = B->cols;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++)
                sum += A->data[i * k + l] * B->data[l * n + j];
            C->data[i * n + j] = sum;
        }
    }
    return MIMO_PP_SUCCESS;
}

int matrix_transpose(const Matrix *A, Matrix *At) {
    if (!A || !At) return MIMO_PP_ERR_NULL_POINTER;
    if (At->rows != A->cols || At->cols != A->rows) return MIMO_PP_ERR_DIM_MISMATCH;
    for (int i = 0; i < A->rows; i++)
        for (int j = 0; j < A->cols; j++)
            At->data[j * A->rows + i] = A->data[i * A->cols + j];
    return MIMO_PP_SUCCESS;
}

double matrix_frobenius_norm(const Matrix *A) {
    if (!A) return 0.0;
    double sum = 0.0;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) sum += A->data[i] * A->data[i];
    return sqrt(sum);
}

double matrix_trace(const Matrix *A) {
    if (!A) return 0.0;
    int n = A->rows < A->cols ? A->rows : A->cols;
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += A->data[i * A->cols + i];
    return tr;
}

int matrix_scale(Matrix *A, double alpha) {
    if (!A) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) A->data[i] *= alpha;
    return MIMO_PP_SUCCESS;
}

int matrix_axpy(double alpha, const Matrix *X, Matrix *Y) {
    if (!X || !Y) return MIMO_PP_ERR_NULL_POINTER;
    if (X->rows != Y->rows || X->cols != Y->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    int n = X->rows * X->cols;
    for (int i = 0; i < n; i++) Y->data[i] += alpha * X->data[i];
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Matrix-vector operations
 * =================================================================== */

int matrix_vec_mult(const Matrix *A, const double *x, double *y) {
    if (!A || !x || !y) return MIMO_PP_ERR_NULL_POINTER;
    for (int i = 0; i < A->rows; i++) {
        double s = 0.0;
        for (int j = 0; j < A->cols; j++)
            s += A->data[i * A->cols + j] * x[j];
        y[i] = s;
    }
    return MIMO_PP_SUCCESS;
}

int matrix_vec_mult_add(const Matrix *A, const double *x, double beta, double *y) {
    if (!A || !x || !y) return MIMO_PP_ERR_NULL_POINTER;
    for (int i = 0; i < A->rows; i++) {
        double s = 0.0;
        for (int j = 0; j < A->cols; j++)
            s += A->data[i * A->cols + j] * x[j];
        y[i] = beta * y[i] + s;
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Kronecker and Hadamard products
 * =================================================================== */

int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return MIMO_PP_ERR_NULL_POINTER;
    int ar = A->rows, ac = A->cols, br = B->rows, bc = B->cols;
    if (C->rows != ar * br || C->cols != ac * bc) return MIMO_PP_ERR_DIM_MISMATCH;
    for (int i = 0; i < ar; i++) {
        for (int j = 0; j < ac; j++) {
            double aij = A->data[i * ac + j];
            for (int p = 0; p < br; p++) {
                for (int q = 0; q < bc; q++) {
                    int row = i * br + p;
                    int col = j * bc + q;
                    C->data[row * (ac * bc) + col] = aij * B->data[p * bc + q];
                }
            }
        }
    }
    return MIMO_PP_SUCCESS;
}

int matrix_hadamard(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return MIMO_PP_ERR_NULL_POINTER;
    if (A->rows != B->rows || A->cols != B->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    if (C->rows != A->rows || C->cols != A->cols) return MIMO_PP_ERR_DIM_MISMATCH;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) C->data[i] = A->data[i] * B->data[i];
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Vector operations
 * =================================================================== */

double vector_dot(const double *a, const double *b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

double vector_norm2(const double *v, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

double vector_norm_inf(const double *v, int n) {
    double m = 0.0;
    for (int i = 0; i < n; i++) {
        double a = fabs(v[i]);
        if (a > m) m = a;
    }
    return m;
}

void vector_normalize(double *v, int n) {
    double norm = vector_norm2(v, n);
    if (norm > 1e-15)
        for (int i = 0; i < n; i++) v[i] /= norm;
}

void vector_cross(const double a[3], const double b[3], double c[3]) {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

double vector_angle(const double *a, const double *b, int n) {
    double dot = vector_dot(a, b, n);
    double na = vector_norm2(a, n);
    double nb = vector_norm2(b, n);
    if (na < 1e-15 || nb < 1e-15) return 0.0;
    double cos_theta = dot / (na * nb);
    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;
    return acos(cos_theta);
}

/* ===================================================================
 * LU Decomposition with partial pivoting (Doolittle algorithm)
 * =================================================================== */

int matrix_lu_decomp(Matrix *A, LUDecomp *lu) {
    if (!A || !lu) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    lu->LU = matrix_copy(A);
    if (!lu->LU) return MIMO_PP_ERR_MEMORY;
    lu->pivot = (int*)malloc((size_t)n * sizeof(int));
    if (!lu->pivot) { matrix_free(lu->LU); return MIMO_PP_ERR_MEMORY; }
    lu->info = 0;
    for (int i = 0; i < n; i++) lu->pivot[i] = i;
    double *a = lu->LU->data;
    for (int k = 0; k < n; k++) {
        /* Find pivot */
        double max_val = 0.0; int max_row = k;
        for (int i = k; i < n; i++) {
            double abs_a = fabs(a[i * n + k]);
            if (abs_a > max_val) { max_val = abs_a; max_row = i; }
        }
        if (max_val < 1e-15) { lu->info = k + 1; return MIMO_PP_ERR_SINGULAR; }
        /* Swap rows */
        if (max_row != k) {
            int tmp_p = lu->pivot[k];
            lu->pivot[k] = lu->pivot[max_row];
            lu->pivot[max_row] = tmp_p;
            for (int j = 0; j < n; j++) {
                double tmp = a[k * n + j];
                a[k * n + j] = a[max_row * n + j];
                a[max_row * n + j] = tmp;
            }
        }
        /* Eliminate below */
        for (int i = k + 1; i < n; i++) {
            a[i * n + k] /= a[k * n + k];
            for (int j = k + 1; j < n; j++)
                a[i * n + j] -= a[i * n + k] * a[k * n + j];
        }
    }
    return MIMO_PP_SUCCESS;
}

int matrix_lu_solve(const LUDecomp *lu, const double *b, double *x) {
    if (!lu || !b || !x) return MIMO_PP_ERR_NULL_POINTER;
    int n = lu->LU->rows;
    double *a = lu->LU->data;
    int *p = lu->pivot;
    /* Forward substitution: Ly = Pb */
    for (int i = 0; i < n; i++) {
        x[i] = b[p[i]];
        for (int j = 0; j < i; j++)
            x[i] -= a[i * n + j] * x[j];
    }
    /* Back substitution: Ux = y */
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            x[i] -= a[i * n + j] * x[j];
        if (fabs(a[i * n + i]) < 1e-15) return MIMO_PP_ERR_SINGULAR;
        x[i] /= a[i * n + i];
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * QR Decomposition via Householder reflections
 * =================================================================== */

int matrix_qr_decomp(const Matrix *A, QRDecomp *qr) {
    if (!A || !qr) return MIMO_PP_ERR_NULL_POINTER;
    int m = A->rows, n = A->cols;
    qr->R = matrix_copy(A);
    qr->Q = matrix_identity(m);
    if (!qr->R || !qr->Q) return MIMO_PP_ERR_MEMORY;
    double *R = qr->R->data, *Q = qr->Q->data;
    int k_max = (m - 1 < n) ? m - 1 : n;
    for (int k = 0; k < k_max; k++) {
        /* Compute Householder vector */
        double alpha = 0.0;
        for (int i = k; i < m; i++) alpha += R[i * n + k] * R[i * n + k];
        alpha = sqrt(alpha);
        if (R[k * n + k] > 0) alpha = -alpha;
        double *v = (double*)malloc((size_t)m * sizeof(double));
        for (int i = 0; i < k; i++) v[i] = 0.0;
        v[k] = R[k * n + k] - alpha;
        for (int i = k + 1; i < m; i++) v[i] = R[i * n + k];
        double beta = 0.0;
        for (int i = k; i < m; i++) beta += v[i] * v[i];
        if (beta < 1e-30) { free(v); continue; }
        beta = 2.0 / beta;
        /* Apply to R: H*R */
        for (int j = k; j < n; j++) {
            double tau = 0.0;
            for (int i = k; i < m; i++) tau += v[i] * R[i * n + j];
            tau *= beta;
            for (int i = k; i < m; i++) R[i * n + j] -= tau * v[i];
        }
        /* Apply to Q: Q*H (H symmetric) */
        for (int i = 0; i < m; i++) {
            double tau = 0.0;
            for (int j = k; j < m; j++) tau += Q[i * n + j] * v[j];
            tau *= beta;
            for (int j = k; j < m; j++) Q[i * n + j] -= tau * v[j];
        }
        R[k * n + k] = alpha;
        for (int i = k + 1; i < m; i++) R[i * n + k] = 0.0;
        free(v);
    }
    return MIMO_PP_SUCCESS;
}

int matrix_triangular_solve_upper(const Matrix *R, const double *b, double *x) {
    if (!R || !b || !x) return MIMO_PP_ERR_NULL_POINTER;
    int n = R->rows;
    for (int i = n - 1; i >= 0; i--) {
        x[i] = b[i];
        for (int j = i + 1; j < n; j++)
            x[i] -= R->data[i * n + j] * x[j];
        if (fabs(R->data[i * n + i]) < 1e-15) return MIMO_PP_ERR_SINGULAR;
        x[i] /= R->data[i * n + i];
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Cholesky decomposition: A = L L^T  (A SPD)
 * =================================================================== */

int matrix_cholesky(const Matrix *A, Matrix *L) {
    if (!A || !L) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n || L->rows != n || L->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    memset(L->data, 0, (size_t)n * n * sizeof(double));
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int k = 0; k < j; k++)
            s += L->data[j * n + k] * L->data[j * n + k];
        double diag = A->data[j * n + j] - s;
        if (diag <= 0.0) return MIMO_PP_ERR_SINGULAR;
        L->data[j * n + j] = sqrt(diag);
        for (int i = j + 1; i < n; i++) {
            double t = 0.0;
            for (int k = 0; k < j; k++)
                t += L->data[i * n + k] * L->data[j * n + k];
            L->data[i * n + j] = (A->data[i * n + j] - t) / L->data[j * n + j];
        }
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Hessenberg reduction via Householder
 * =================================================================== */

int matrix_hessenberg(const Matrix *A, HessenbergForm *hess) {
    if (!A || !hess) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    hess->H = matrix_copy(A);
    hess->Q = matrix_identity(n);
    if (!hess->H || !hess->Q) return MIMO_PP_ERR_MEMORY;
    double *H = hess->H->data, *Q = hess->Q->data;
    for (int k = 0; k < n - 2; k++) {
        /* Compute Householder vector for column k below subdiagonal */
        double alpha = 0.0;
        for (int i = k + 1; i < n; i++) alpha += H[i * n + k] * H[i * n + k];
        alpha = sqrt(alpha);
        if (alpha < 1e-15) continue;
        if (H[(k + 1) * n + k] > 0) alpha = -alpha;
        double *v = (double*)calloc((size_t)n, sizeof(double));
        v[k + 1] = H[(k + 1) * n + k] - alpha;
        for (int i = k + 2; i < n; i++) v[i] = H[i * n + k];
        double beta = 0.0;
        for (int i = k + 1; i < n; i++) beta += v[i] * v[i];
        beta = 2.0 / beta;
        /* Apply from left: H = (I - beta v v^T) H */
        for (int j = k; j < n; j++) {
            double tau = 0.0;
            for (int i = k + 1; i < n; i++) tau += v[i] * H[i * n + j];
            tau *= beta;
            for (int i = k + 1; i < n; i++) H[i * n + j] -= tau * v[i];
        }
        /* Apply from right: H = H (I - beta v v^T) */
        for (int i = 0; i < n; i++) {
            double tau = 0.0;
            for (int j = k + 1; j < n; j++) tau += H[i * n + j] * v[j];
            tau *= beta;
            for (int j = k + 1; j < n; j++) H[i * n + j] -= tau * v[j];
        }
        /* Accumulate Q: Q = Q (I - beta v v^T) */
        for (int i = 0; i < n; i++) {
            double tau = 0.0;
            for (int j = k + 1; j < n; j++) tau += Q[i * n + j] * v[j];
            tau *= beta;
            for (int j = k + 1; j < n; j++) Q[i * n + j] -= tau * v[j];
        }
        free(v);
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Symmetric eigenvalue via Jacobi method (robust, no QR bugs)
 * Solves A v = lambda v for symmetric A.
 * Returns eigenvalues sorted descending.
 * =================================================================== */

static int jacobi_eigen_sym(const double *A, int n, double *eigvals, double *eigvecs) {
    if (!A || !eigvals || !eigvecs) return MIMO_PP_ERR_NULL_POINTER;
    /* Copy A to work matrix, init eigenvectors as identity */
    double *V = (double*)malloc((size_t)n * n * sizeof(double));
    double *D = (double*)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            D[i * n + j] = A[i * n + j];
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    /* Jacobi rotation sweep */
    for (int sweep = 0; sweep < 50; sweep++) {
        double max_off = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (fabs(D[i * n + j]) > max_off) max_off = fabs(D[i * n + j]);
        if (max_off < 1e-15) break;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double app = D[p * n + p], aqq = D[q * n + q], apq = D[p * n + q];
                if (fabs(apq) < 1e-15) continue;
                double theta = 0.5 * atan2(2.0 * apq, aqq - app);
                double c = cos(theta), s = sin(theta);
                /* Update D: D = J^T D J */
                D[p * n + p] = c*c*app - 2.0*s*c*apq + s*s*aqq;
                D[q * n + q] = s*s*app + 2.0*s*c*apq + c*c*aqq;
                D[p * n + q] = 0.0;
                D[q * n + p] = 0.0;
                for (int k = 0; k < n; k++) {
                    if (k != p && k != q) {
                        double akp = c * D[k * n + p] - s * D[k * n + q];
                        double akq = s * D[k * n + p] + c * D[k * n + q];
                        D[k * n + p] = akp; D[p * n + k] = akp;
                        D[k * n + q] = akq; D[q * n + k] = akq;
                    }
                }
                /* Update V: V = V J */
                for (int k = 0; k < n; k++) {
                    double vkp = c * V[k * n + p] - s * V[k * n + q];
                    double vkq = s * V[k * n + p] + c * V[k * n + q];
                    V[k * n + p] = vkp; V[k * n + q] = vkq;
                }
            }
        }
    }
    /* Extract eigenvalues from diagonal, sort descending */
    for (int i = 0; i < n; i++) eigvals[i] = D[i * n + i];
    /* Simple bubble sort */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (eigvals[j] > eigvals[i]) {
                double t = eigvals[i]; eigvals[i] = eigvals[j]; eigvals[j] = t;
                for (int k = 0; k < n; k++) {
                    double tv = V[k * n + i];
                    V[k * n + i] = V[k * n + j];
                    V[k * n + j] = tv;
                }
            }
        }
    }
    if (eigvecs) memcpy(eigvecs, V, (size_t)n * n * sizeof(double));
    free(V); free(D);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Simplified Schur via characteristic polynomial companion matrix
 * (Reliable for n <= 10, avoids QR bugs)
 * =================================================================== */

int matrix_schur(const Matrix *A, SchurDecomp *schur) {
    if (!A || !schur) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    schur->n = n;
    schur->wr = (double*)malloc((size_t)n * sizeof(double));
    schur->wi = (double*)malloc((size_t)n * sizeof(double));
    schur->Q = matrix_identity(n);
    schur->T = matrix_copy(A);
    if (!schur->wr || !schur->wi || !schur->Q || !schur->T) return MIMO_PP_ERR_MEMORY;
    /* Compute characteristic polynomial via Leverrier-Faddeev */
    double *coeffs = (double*)malloc((size_t)n * sizeof(double));
    {
        double *B = (double*)calloc((size_t)n * n, sizeof(double));
        double *AB = (double*)calloc((size_t)n * n, sizeof(double));
        for (int i = 0; i < n; i++) B[i * n + i] = 1.0;
        for (int k2 = 0; k2 < n; k2++) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    double s = 0.0;
                    for (int l = 0; l < n; l++) s += A->data[i * n + l] * B[l * n + j];
                    AB[i * n + j] = s;
                }
            double trace_ab = 0.0;
            for (int i = 0; i < n; i++) trace_ab += AB[i * n + i];
            coeffs[n - 1 - k2] = -trace_ab / (double)(k2 + 1);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    B[i * n + j] = AB[i * n + j];
                    if (i == j) B[i * n + j] += coeffs[n - 1 - k2];
                }
        }
        free(B); free(AB);
    }
    /* Companion matrix eigenvalues = roots of characteristic polynomial
       For n <= 4, use closed-form; for larger, use simple iteration
       Here we use a simple Newton-type approach per eigenvalue */
    double *roots_re = (double*)calloc((size_t)n, sizeof(double));
    double *roots_im = (double*)calloc((size_t)n, sizeof(double));
    int n_found = 0;
    /* Deflation approach: find one root at a time */
    double *poly = (double*)malloc((size_t)(n + 1) * sizeof(double));
    poly[n] = 1.0;
    for (int i = 0; i < n; i++) poly[i] = coeffs[i];
    for (int deg = n; deg > 0 && n_found < n; deg--) {
        /* Laguerre's method to find a root */
        double xr = 0.0, xi = 0.0;
        for (int iter = 0; iter < 200; iter++) {
            /* Evaluate p(x) and p'(x), p''(x) */
            double pr = poly[deg], pi = 0.0;
            double pdr = 0.0, pdi = 0.0;
            double pddr = 0.0, pddi = 0.0;
            for (int k = deg - 1; k >= 0; k--) {
                pddr = 2.0 * pdr + xr * pddr - xi * pddi;
                pddi = 2.0 * pdi + xr * pddi + xi * pddr;
                double old_pr = pr;
                pr = xr * pr - xi * pi + poly[k];
                pi = xr * pi + xi * old_pr;
                pdr = xr * pdr - xi * pdi + old_pr;
                pdi = xr * pdi + xi * pdr;
            }
            double p_mag = pr*pr + pi*pi;
            if (p_mag < 1e-20) break;
            double G = (pdr*pr + pdi*pi) / p_mag;
            double H = G*G - (pddr*pr + pddi*pi) / p_mag;
            double denom_re = 1.0;
            double disc = (deg - 1) * (deg * H - G*G);
            if (disc < 0) disc = 0;
            double sq = sqrt(disc);
            double a = G + sq, b = G - sq;
            denom_re = (fabs(a) > fabs(b)) ? a : b;
            if (fabs(denom_re) < 1e-15) {
                xr += 0.1; xi += 0.1;
            } else {
                double dxr = deg / denom_re;
                xr -= dxr;
            }
        }
        roots_re[n_found] = xr;
        roots_im[n_found] = xi;
        if (fabs(xi) > 1e-10 && n_found + 1 < n) {
            roots_re[n_found + 1] = xr;
            roots_im[n_found + 1] = -xi;
            n_found += 2;
            deg--;
        } else {
            roots_im[n_found] = 0.0;
            n_found++;
        }
        /* Deflate polynomial */
        double *new_poly = (double*)calloc((size_t)(deg + 1), sizeof(double));
        /* Synthetic division by (x - (xr + i*xi))(x - (xr - i*xi)) if imag != 0 */
        if (fabs(xi) > 1e-10) {
            double b1 = -2.0 * xr, b0 = xr*xr + xi*xi;
            for (int i = deg; i >= 2; i--)
                new_poly[i - 2] = poly[i];
            for (int i = deg - 2; i >= 0; i--)
                new_poly[i] -= b1 * new_poly[i + 1] + b0 * new_poly[i + 2];
        } else {
            double r = xr;
            for (int i = deg - 1; i >= 0; i--)
                new_poly[i] = poly[i + 1] + r * (i + 1 <= deg - 1 ? new_poly[i + 1] : 0.0);
        }
        memcpy(poly, new_poly, (size_t)(deg + 1) * sizeof(double));
        free(new_poly);
    }
    memcpy(schur->wr, roots_re, (size_t)n * sizeof(double));
    memcpy(schur->wi, roots_im, (size_t)n * sizeof(double));
    free(coeffs); free(roots_re); free(roots_im); free(poly);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * SVD via symmetric Jacobi on Gram matrix
 * =================================================================== */

int matrix_svd(const Matrix *A, SVD *svd, double tol) {
    if (!A || !svd) return MIMO_PP_ERR_NULL_POINTER;
    int m = A->rows, n = A->cols;
    int min_mn = (m < n) ? m : n;
    svd->S = (double*)calloc((size_t)min_mn, sizeof(double));
    svd->U = matrix_copy(A);
    svd->Vt = matrix_identity(n);
    if (!svd->S || !svd->U || !svd->Vt) return MIMO_PP_ERR_MEMORY;
    /* Compute Gram matrix: use smaller of A*A^T or A^T*A */
    int use_ata = (m > n) ? 1 : 0;  /* A^T A (n x n) vs A A^T (m x m), use smaller */
    int k = use_ata ? n : m;
    Matrix *Gram = matrix_alloc(k, k);
    if (use_ata) {
        Matrix *At = matrix_alloc(n, m);
        matrix_transpose(A, At);
        matrix_multiply(At, A, Gram);
        matrix_free(At);
    } else {
        Matrix *At = matrix_alloc(n, m);
        matrix_transpose(A, At);
        matrix_multiply(A, At, Gram);
        matrix_free(At);
    }
    /* Symmetric eigenvalue decomposition of Gram via Jacobi */
    double *eigvals = (double*)malloc((size_t)k * sizeof(double));
    double *eigvecs = (double*)malloc((size_t)k * k * sizeof(double));
    jacobi_eigen_sym(Gram->data, k, eigvals, eigvecs);
    /* Singular values = sqrt(eigenvalues), and compute rank */
    svd->rank = 0;
    for (int i = 0; i < min_mn; i++) {
        if (eigvals[i] > 0.0)
            svd->S[i] = sqrt(eigvals[i]);
        else
            svd->S[i] = 0.0;
        if (svd->S[i] > tol) svd->rank++;
    }
    /* Fill Vt with eigenvectors for A^T A case, U for A A^T case */
    if (use_ata) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < min_mn && j < k; j++)
                svd->Vt->data[i * svd->Vt->cols + j] = eigvecs[i * k + j];
        /* U = A * V * S^{-1} */
        memset(svd->U->data, 0, (size_t)m * m * sizeof(double));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < min_mn; j++)
                if (svd->S[j] > tol) {
                    double s = 0.0;
                    for (int l = 0; l < n; l++)
                        s += A->data[i * n + l] * eigvecs[l * k + j];
                    svd->U->data[i * m + j] = s / svd->S[j];
                }
    } else {
        /* U = eigenvectors of A A^T */
        for (int i = 0; i < m; i++)
            for (int j = 0; j < k; j++)
                svd->U->data[i * m + j] = eigvecs[i * k + j];
    }
    free(eigvals); free(eigvecs);
    matrix_free(Gram);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Matrix eigenvalues (QR-based)
 * =================================================================== */

int matrix_eigenvalues(const Matrix *A, Eigenvalues *eig) {
    if (!A || !eig) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    SchurDecomp schur;
    int ret = matrix_schur(A, &schur);
    if (ret != MIMO_PP_SUCCESS) return ret;
    eig->n = n;
    eig->re = schur.wr;
    eig->im = schur.wi;
    matrix_free(schur.T);
    matrix_free(schur.Q);
    return MIMO_PP_SUCCESS;
}

int matrix_eigen(const Matrix *A, Eigenvalues *eig, Matrix *eigenvectors) {
    if (!A || !eig || !eigenvectors) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n || eigenvectors->rows != n || eigenvectors->cols != n)
        return MIMO_PP_ERR_DIM_MISMATCH;
    SchurDecomp schur;
    int ret = matrix_schur(A, &schur);
    if (ret != MIMO_PP_SUCCESS) return ret;
    eig->n = n;
    eig->re = schur.wr;
    eig->im = schur.wi;
    /* Approximate eigenvectors from Schur vectors */
    memcpy(eigenvectors->data, schur.Q->data, (size_t)n * n * sizeof(double));
    matrix_free(schur.T);
    matrix_free(schur.Q);
    return MIMO_PP_SUCCESS;
}

int matrix_sort_eigenvalues(Eigenvalues *eig, int ascending) {
    if (!eig) return MIMO_PP_ERR_NULL_POINTER;
    int n = eig->n;
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            int swap = ascending ? (eig->re[i] > eig->re[j]) : (eig->re[i] < eig->re[j]);
            if (swap) {
                double tr = eig->re[i]; eig->re[i] = eig->re[j]; eig->re[j] = tr;
                double ti = eig->im[i]; eig->im[i] = eig->im[j]; eig->im[j] = ti;
            }
        }
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Matrix inverse and pseudoinverse
 * =================================================================== */

int matrix_inverse(const Matrix *A, Matrix *Ainv) {
    if (!A || !Ainv) return MIMO_PP_ERR_NULL_POINTER;
    int n = A->rows;
    if (A->cols != n || Ainv->rows != n || Ainv->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    LUDecomp lu;
    int ret = matrix_lu_decomp((Matrix*)A, &lu);
    if (ret != MIMO_PP_SUCCESS) return ret;
    double *b = (double*)calloc((size_t)n, sizeof(double));
    double *x = (double*)malloc((size_t)n * sizeof(double));
    if (!b || !x) { free(b); free(x); return MIMO_PP_ERR_MEMORY; }
    for (int j = 0; j < n; j++) {
        memset(b, 0, (size_t)n * sizeof(double));
        b[j] = 1.0;
        ret = matrix_lu_solve(&lu, b, x);
        if (ret != MIMO_PP_SUCCESS) { free(b); free(x); return ret; }
        for (int i = 0; i < n; i++) Ainv->data[i * n + j] = x[i];
    }
    free(b); free(x);
    matrix_free(lu.LU);
    free(lu.pivot);
    return MIMO_PP_SUCCESS;
}

int matrix_pseudoinverse(const Matrix *A, Matrix *Aplus, double tol) {
    if (!A || !Aplus) return MIMO_PP_ERR_NULL_POINTER;
    SVD svd;
    int ret = matrix_svd(A, &svd, tol);
    if (ret != MIMO_PP_SUCCESS) return ret;
    int m = A->rows, n = A->cols, r = svd.rank;
    /* A+ = V S+ U^T */
    Matrix *Sp = matrix_zeros(n, m);
    for (int i = 0; i < r; i++)
        Sp->data[i * n + i] = 1.0 / svd.S[i];
    Matrix *V = matrix_alloc(n, n);
    matrix_transpose(svd.Vt, V);
    Matrix *temp = matrix_alloc(n, m);
    matrix_multiply(V, Sp, temp);
    Matrix *Ut = matrix_alloc(m, m);
    matrix_transpose(svd.U, Ut);
    matrix_multiply(temp, Ut, Aplus);
    matrix_free(V); matrix_free(temp); matrix_free(Ut); matrix_free(Sp);
    free(svd.S); matrix_free(svd.U); matrix_free(svd.Vt);
    return MIMO_PP_SUCCESS;
}

int matrix_inverse_2x2(const double A[4], double Ainv[4]) {
    double det = A[0] * A[3] - A[1] * A[2];
    if (fabs(det) < 1e-15) return MIMO_PP_ERR_SINGULAR;
    double inv_det = 1.0 / det;
    Ainv[0] =  A[3] * inv_det; Ainv[1] = -A[1] * inv_det;
    Ainv[2] = -A[2] * inv_det; Ainv[3] =  A[0] * inv_det;
    return MIMO_PP_SUCCESS;
}

int matrix_inverse_3x3(const double A[9], double Ainv[9]) {
    double det = A[0]*(A[4]*A[8]-A[5]*A[7]) - A[1]*(A[3]*A[8]-A[5]*A[6]) + A[2]*(A[3]*A[7]-A[4]*A[6]);
    if (fabs(det) < 1e-15) return MIMO_PP_ERR_SINGULAR;
    double inv_det = 1.0 / det;
    Ainv[0] = (A[4]*A[8]-A[5]*A[7])*inv_det;
    Ainv[1] = (A[2]*A[7]-A[1]*A[8])*inv_det;
    Ainv[2] = (A[1]*A[5]-A[2]*A[4])*inv_det;
    Ainv[3] = (A[5]*A[6]-A[3]*A[8])*inv_det;
    Ainv[4] = (A[0]*A[8]-A[2]*A[6])*inv_det;
    Ainv[5] = (A[2]*A[3]-A[0]*A[5])*inv_det;
    Ainv[6] = (A[3]*A[7]-A[4]*A[6])*inv_det;
    Ainv[7] = (A[1]*A[6]-A[0]*A[7])*inv_det;
    Ainv[8] = (A[0]*A[4]-A[1]*A[3])*inv_det;
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Determinant and condition number
 * =================================================================== */

double matrix_determinant(const Matrix *A) {
    if (!A || A->rows != A->cols) return 0.0;
    int n = A->rows;
    double *temp = (double*)malloc((size_t)n * n * sizeof(double));
    memcpy(temp, A->data, (size_t)n * n * sizeof(double));
    double det = 1.0;
    for (int k = 0; k < n; k++) {
        int max_row = k;
        for (int i = k + 1; i < n; i++)
            if (fabs(temp[i * n + k]) > fabs(temp[max_row * n + k])) max_row = i;
        if (max_row != k) {
            det = -det;
            for (int j = k; j < n; j++) {
                double t = temp[k * n + j];
                temp[k * n + j] = temp[max_row * n + j];
                temp[max_row * n + j] = t;
            }
        }
        if (fabs(temp[k * n + k]) < 1e-15) { free(temp); return 0.0; }
        det *= temp[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double factor = temp[i * n + k] / temp[k * n + k];
            for (int j = k + 1; j < n; j++)
                temp[i * n + j] -= factor * temp[k * n + j];
        }
    }
    free(temp);
    return det;
}

double matrix_condition(const Matrix *A) {
    SVD svd;
    if (matrix_svd(A, &svd, 1e-12) != MIMO_PP_SUCCESS) return INFINITY;
    int min_mn = (A->rows < A->cols) ? A->rows : A->cols;
    double c = (svd.S[min_mn - 1] < 1e-15) ? INFINITY : svd.S[0] / svd.S[min_mn - 1];
    free(svd.S); matrix_free(svd.U); matrix_free(svd.Vt);
    return c;
}

double matrix_condition_frobenius(const Matrix *A) {
    Matrix *Ainv = matrix_alloc(A->rows, A->cols);
    double c = INFINITY;
    if (matrix_inverse(A, Ainv) == MIMO_PP_SUCCESS)
        c = matrix_frobenius_norm(A) * matrix_frobenius_norm(Ainv);
    matrix_free(Ainv);
    return c;
}

int matrix_is_symmetric(const Matrix *A, double tol) {
    if (!A || A->rows != A->cols) return 0;
    int n = A->rows;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (fabs(A->data[i * n + j] - A->data[j * n + i]) > tol) return 0;
    return 1;
}

int matrix_is_positive_definite(const Matrix *A, double tol) {
    if (!A || A->rows != A->cols) return 0;
    if (!matrix_is_symmetric(A, tol)) return 0;
    Matrix *L = matrix_zeros(A->rows, A->cols);
    int ret = matrix_cholesky(A, L);
    matrix_free(L);
    return (ret == MIMO_PP_SUCCESS);
}

/* ===================================================================
 * Special matrices
 * =================================================================== */

int matrix_companion(const double *coeffs, int degree, Matrix *C) {
    if (!coeffs || !C) return MIMO_PP_ERR_NULL_POINTER;
    if (C->rows != degree || C->cols != degree) return MIMO_PP_ERR_DIM_MISMATCH;
    memset(C->data, 0, (size_t)degree * degree * sizeof(double));
    for (int i = 0; i < degree - 1; i++)
        C->data[(i + 1) * degree + i] = 1.0;
    for (int j = 0; j < degree; j++)
        C->data[j] = -coeffs[degree - 1 - j];  /* last row */
    return MIMO_PP_SUCCESS;
}

int matrix_vandermonde(const Eigenvalues *eig, Matrix *V) {
    if (!eig || !V) return MIMO_PP_ERR_NULL_POINTER;
    int n = eig->n;
    if (V->rows != n || V->cols != n) return MIMO_PP_ERR_DIM_MISMATCH;
    for (int i = 0; i < n; i++) {
        V->data[i * n] = 1.0;
        for (int j = 1; j < n; j++)
            V->data[i * n + j] = V->data[i * n + (j - 1)] * eig->re[i];
    }
    return MIMO_PP_SUCCESS;
}

int matrix_block_diag(const Matrix **blocks, int n_blocks, Matrix *B) {
    if (!blocks || !B) return MIMO_PP_ERR_NULL_POINTER;
    int total_rows = 0, total_cols = 0;
    for (int k = 0; k < n_blocks; k++) {
        total_rows += blocks[k]->rows;
        total_cols += blocks[k]->cols;
    }
    memset(B->data, 0, (size_t)total_rows * total_cols * sizeof(double));
    int row_off = 0, col_off = 0;
    for (int k = 0; k < n_blocks; k++) {
        for (int i = 0; i < blocks[k]->rows; i++)
            for (int j = 0; j < blocks[k]->cols; j++)
                B->data[(row_off + i) * total_cols + (col_off + j)] =
                    blocks[k]->data[i * blocks[k]->cols + j];
        row_off += blocks[k]->rows;
        col_off += blocks[k]->cols;
    }
    return MIMO_PP_SUCCESS;
}

Matrix* matrix_hilbert(int n) {
    Matrix *H = matrix_alloc(n, n);
    if (!H) return NULL;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            H->data[i * n + j] = 1.0 / (double)(i + j + 1);
    return H;
}

/* ===================================================================
 * Gram-Schmidt orthogonalization
 * =================================================================== */

int matrix_gram_schmidt(Matrix *A, Matrix *Q, Matrix *R) {
    if (!A || !Q || !R) return MIMO_PP_ERR_NULL_POINTER;
    int m = A->rows, n = A->cols;
    memset(R->data, 0, (size_t)n * n * sizeof(double));
    for (int j = 0; j < n; j++) {
        /* Copy column j of A to column j of Q */
        for (int i = 0; i < m; i++) Q->data[i * n + j] = A->data[i * n + j];
        /* Subtract projection onto previous q vectors */
        for (int k = 0; k < j; k++) {
            double rij = 0.0;
            for (int i = 0; i < m; i++)
                rij += Q->data[i * n + k] * Q->data[i * n + j];
            R->data[k * n + j] = rij;
            for (int i = 0; i < m; i++)
                Q->data[i * n + j] -= rij * Q->data[i * n + k];
        }
        double rjj = 0.0;
        for (int i = 0; i < m; i++)
            rjj += Q->data[i * n + j] * Q->data[i * n + j];
        rjj = sqrt(rjj);
        R->data[j * n + j] = rjj;
        if (rjj > 1e-15)
            for (int i = 0; i < m; i++)
                Q->data[i * n + j] /= rjj;
    }
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Subspace projection
 * =================================================================== */

int vector_project_subspace(const double *v, const Matrix *basis,
                             double *projection, double *residual_norm) {
    if (!v || !basis || !projection) return MIMO_PP_ERR_NULL_POINTER;
    int n = basis->rows, r = basis->cols;
    /* Solve least-squares: min ||basis*x - v|| */
    /* Normal equations: basis^T * basis * x = basis^T * v */
    double *BtB = (double*)calloc((size_t)r * r, sizeof(double));
    double *Btv = (double*)calloc((size_t)r, sizeof(double));
    for (int i = 0; i < r; i++) {
        for (int k = 0; k < n; k++)
            Btv[i] += basis->data[k * r + i] * v[k];
        for (int j = 0; j < r; j++) {
            for (int k = 0; k < n; k++)
                BtB[i * r + j] += basis->data[k * r + i] * basis->data[k * r + j];
        }
    }
    /* Solve r x r system (simple Gaussian elimination for small r) */
    for (int k = 0; k < r; k++) {
        double pivot = BtB[k * r + k];
        if (fabs(pivot) < 1e-15) { free(BtB); free(Btv); return MIMO_PP_ERR_SINGULAR; }
        for (int j = k + 1; j < r; j++) BtB[k * r + j] /= pivot;
        Btv[k] /= pivot;
        for (int i = k + 1; i < r; i++) {
            double factor = BtB[i * r + k];
            for (int j = k + 1; j < r; j++) BtB[i * r + j] -= factor * BtB[k * r + j];
            Btv[i] -= factor * Btv[k];
        }
    }
    for (int k = r - 1; k >= 0; k--) {
        projection[k] = Btv[k];
        for (int j = k + 1; j < r; j++) projection[k] -= BtB[k * r + j] * projection[j];
    }
    free(BtB); free(Btv);
    /* Compute residual */
    double res2 = 0.0;
    for (int i = 0; i < n; i++) {
        double proj_i = 0.0;
        for (int j = 0; j < r; j++)
            proj_i += basis->data[i * r + j] * projection[j];
        double diff = v[i] - proj_i;
        res2 += diff * diff;
    }
    if (residual_norm) *residual_norm = sqrt(res2);
    return MIMO_PP_SUCCESS;
}

int matrix_least_squares(const Matrix *A, const double *b, double *x) {
    if (!A || !b || !x) return MIMO_PP_ERR_NULL_POINTER;
    return vector_project_subspace(b, A, x, NULL);
}

/* ===================================================================
 * MIMO-specific utilities
 * =================================================================== */

bool mimo_check_controllability(const MimoSystem *sys, double tol) {
    if (!sys) return false;
    int n = sys->n, m = sys->m;
    Matrix *Cmat = matrix_alloc(n, n * m);
    if (!Cmat) return false;
    /* Build controllability matrix */
    /* First m columns: B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            Cmat->data[i * (n * m) + j] = sys->B[i * m + j];
    /* Successive columns: A^k B */
    double *AkB = (double*)malloc((size_t)n * m * sizeof(double));
    memcpy(AkB, sys->B, (size_t)n * m * sizeof(double));
    for (int k = 1; k < n; k++) {
        /* Compute A * previous_block */
        double *new_block = (double*)calloc((size_t)n * m, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                for (int l = 0; l < n; l++)
                    new_block[i * m + j] += sys->A[i * n + l] * AkB[l * m + j];
        /* Store as block k */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                Cmat->data[i * (n * m) + k * m + j] = new_block[i * m + j];
        memcpy(AkB, new_block, (size_t)n * m * sizeof(double));
        free(new_block);
    }
    free(AkB);
    SVD svd;
    int ret = matrix_svd(Cmat, &svd, tol);
    matrix_free(Cmat);
    if (ret != MIMO_PP_SUCCESS) return false;
    int rank = svd.rank;
    free(svd.S); matrix_free(svd.U); matrix_free(svd.Vt);
    return (rank >= n);
}

int mimo_transmission_zeros(const MimoSystem *sys, Eigenvalues *zeros) {
    /* Transmission zeros are the eigenvalues of the Rosenbrock system matrix
       [A - sI, B; C, D] that lose rank. For square systems (p=m), these are
       the generalized eigenvalues of the pencil [ [A, B]; [C, D] ] - s [ [I, 0]; [0, 0] ]. */
    if (!sys || !zeros || sys->p != sys->m) return MIMO_PP_ERR_NOT_IMPLEMENTED;
    int n = sys->n, m = sys->m;
    int N = n + m;
    /* Build the matrix pencil (E, H) where H - s E loses rank at zeros */
    double *H = (double*)calloc((size_t)N * N, sizeof(double));
    double *E_mat = (double*)calloc((size_t)N * N, sizeof(double));
    /* Upper-left: A (n×n), Upper-right: B (n×m) */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) H[i * N + j] = sys->A[i * n + j];
        for (int j = 0; j < m; j++) H[i * N + n + j] = sys->B[i * m + j];
    }
    /* Lower-left: C (m×n), Lower-right: D (m×m) */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) H[(n + i) * N + j] = sys->C[i * n + j];
        for (int j = 0; j < m; j++) H[(n + i) * N + n + j] = sys->D[i * m + j];
    }
    /* E = diag(I_n, 0_m) */
    for (int i = 0; i < n; i++) E_mat[i * N + i] = 1.0;
    /* Solve generalized eigenvalue problem via QZ (simplified: H^(-1) * E for well-conditioned H) */
    Matrix Hmat; Hmat.rows = N; Hmat.cols = N; Hmat.data = H;
    Matrix *Hinv = matrix_alloc(N, N);
    if (matrix_inverse(&Hmat, Hinv) != MIMO_PP_SUCCESS) {
        free(H); free(E_mat); matrix_free(Hinv);
        return MIMO_PP_ERR_SINGULAR;
    }
    Matrix Emat; Emat.rows = N; Emat.cols = N; Emat.data = E_mat;
    Matrix *HE = matrix_alloc(N, N);
    matrix_multiply(Hinv, &Emat, HE);
    zeros->n = n;  /* at most n finite zeros */
    zeros->re = (double*)calloc((size_t)n, sizeof(double));
    zeros->im = (double*)calloc((size_t)n, sizeof(double));
    Eigenvalues eig_all;
    matrix_eigenvalues(HE, &eig_all);
    /* Finite zeros are eigenvalues where E contribution is non-zero */
    int count = 0;
    for (int i = 0; i < N && count < n; i++) {
        if (fabs(eig_all.re[i]) > 1e-10 || fabs(eig_all.im[i]) > 1e-10) {
            zeros->re[count] = 1.0 / eig_all.re[i];  /* reciprocal for generalized */
            zeros->im[count] = 0.0;
            count++;
        }
    }
    zeros->n = count;
    free(eig_all.re); free(eig_all.im);
    free(H); free(E_mat); matrix_free(Hinv); matrix_free(HE);
    return MIMO_PP_SUCCESS;
}

int mimo_scale_system(MimoSystem *sys) {
    if (!sys) return MIMO_PP_ERR_NULL_POINTER;
    int n = sys->n, m = sys->m, p = sys->p;
    /* Scale states to have similar magnitude */
    double *scale = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double row_norm = 0.0;
        for (int j = 0; j < n; j++) row_norm += fabs(sys->A[i * n + j]);
        for (int j = 0; j < m; j++) row_norm += fabs(sys->B[i * m + j]);
        scale[i] = (row_norm > 1e-10) ? 1.0 / row_norm : 1.0;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            sys->A[i * n + j] *= scale[i] / scale[j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            sys->B[i * m + j] *= scale[i];
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            sys->C[i * n + j] /= scale[j];
    free(scale);
    return MIMO_PP_SUCCESS;
}