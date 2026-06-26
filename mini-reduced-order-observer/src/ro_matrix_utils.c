/**
 * @file ro_matrix_utils.c
 * @brief Self-contained matrix/vector utility implementations for reduced-order observer
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: Matrix/Vector create, free, access, basic ops
 *   L3: Matrix multiplication, inverse, decompositions (LU, Cholesky)
 *   L5: Eigenvalue computation via QR algorithm, Lyapunov solver
 *
 * This module is fully self-contained — no external linear algebra library needed.
 * All matrix ops used by the reduced-order observer are implemented here.
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Press et al., Numerical Recipes in C (3rd Ed, 2007)
 */

#include "reduced_observer_types.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>

/* =========================================================================
 * L1: Matrix Creation / Destruction
 * ========================================================================= */

RO_Matrix* ro_matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    RO_Matrix *m = (RO_Matrix*)malloc(sizeof(RO_Matrix));
    if (!m) return NULL;
    m->data = (double*)calloc((size_t)rows * cols, sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->rows = rows;
    m->cols = cols;
    return m;
}

RO_Matrix* ro_matrix_create_zero(int rows, int cols) {
    return ro_matrix_create(rows, cols);
}

RO_Matrix* ro_matrix_create_identity(int n) {
    RO_Matrix *m = ro_matrix_create(n, n);
    if (!m) return NULL;
    for (int i = 0; i < n; i++) {
        m->data[i * n + i] = 1.0;
    }
    return m;
}

RO_Matrix* ro_matrix_create_copy(const RO_Matrix *src) {
    if (!src) return NULL;
    RO_Matrix *m = ro_matrix_create(src->rows, src->cols);
    if (!m) return NULL;
    memcpy(m->data, src->data, (size_t)src->rows * src->cols * sizeof(double));
    return m;
}

RO_Matrix* ro_matrix_create_from_array(const double *vals, int rows, int cols) {
    if (!vals || rows <= 0 || cols <= 0) return NULL;
    RO_Matrix *m = ro_matrix_create(rows, cols);
    if (!m) return NULL;
    memcpy(m->data, vals, (size_t)rows * cols * sizeof(double));
    return m;
}

void ro_matrix_free(RO_Matrix *m) {
    if (m) {
        free(m->data);
        free(m);
    }
}

/* =========================================================================
 * L1: Matrix Element Access
 * ========================================================================= */

double ro_matrix_get(const RO_Matrix *m, int i, int j) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return 0.0;
    return m->data[i * m->cols + j];
}

void ro_matrix_set(RO_Matrix *m, int i, int j, double val) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return;
    m->data[i * m->cols + j] = val;
}

void ro_matrix_print(const RO_Matrix *m, const char *name) {
    if (!m) { printf("%s = NULL\n", name ? name : "matrix"); return; }
    printf("%s (%d×%d):\n", name ? name : "matrix", m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        printf("  ");
        for (int j = 0; j < m->cols; j++) {
            printf("%12.6f ", m->data[i * m->cols + j]);
        }
        printf("\n");
    }
}

/* =========================================================================
 * L3: Matrix Arithmetic Operations
 * ========================================================================= */

RO_Matrix* ro_matrix_add(const RO_Matrix *a, const RO_Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    RO_Matrix *r = ro_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++) {
        r->data[i] = a->data[i] + b->data[i];
    }
    return r;
}

RO_Matrix* ro_matrix_sub(const RO_Matrix *a, const RO_Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    RO_Matrix *r = ro_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++) {
        r->data[i] = a->data[i] - b->data[i];
    }
    return r;
}

RO_Matrix* ro_matrix_mult(const RO_Matrix *a, const RO_Matrix *b) {
    if (!a || !b || a->cols != b->rows) return NULL;
    RO_Matrix *r = ro_matrix_create(a->rows, b->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows; i++) {
        for (int j = 0; j < b->cols; j++) {
            double sum = 0.0;
            for (int k = 0; k < a->cols; k++) {
                sum += a->data[i * a->cols + k] * b->data[k * b->cols + j];
            }
            r->data[i * b->cols + j] = sum;
        }
    }
    return r;
}

RO_Matrix* ro_matrix_transpose(const RO_Matrix *m) {
    if (!m) return NULL;
    RO_Matrix *r = ro_matrix_create(m->cols, m->rows);
    if (!r) return NULL;
    for (int i = 0; i < m->rows; i++) {
        for (int j = 0; j < m->cols; j++) {
            r->data[j * m->rows + i] = m->data[i * m->cols + j];
        }
    }
    return r;
}

RO_Matrix* ro_matrix_scale(const RO_Matrix *m, double scalar) {
    if (!m) return NULL;
    RO_Matrix *r = ro_matrix_create_copy(m);
    if (!r) return NULL;
    for (int i = 0; i < r->rows * r->cols; i++) {
        r->data[i] *= scalar;
    }
    return r;
}

/* =========================================================================
 * L3: Matrix Inverse via LU Decomposition with Partial Pivoting
 * ========================================================================= */

/**
 * @brief LU decomposition with partial pivoting (in-place).
 * Returns permutation vector piv (size n), caller frees.
 */
static int* lu_decompose(double *a, int n) {
    int *piv = (int*)malloc((size_t)n * sizeof(int));
    if (!piv) return NULL;
    for (int i = 0; i < n; i++) piv[i] = i;

    for (int k = 0; k < n - 1; k++) {
        /* Find pivot */
        int pmax = k;
        double vmax = fabs(a[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(a[i * n + k]);
            if (v > vmax) { vmax = v; pmax = i; }
        }

        if (vmax < 1e-15) { free(piv); return NULL; } /* Singular */

        /* Swap rows */
        if (pmax != k) {
            int tmp = piv[k]; piv[k] = piv[pmax]; piv[pmax] = tmp;
            for (int j = 0; j < n; j++) {
                double t = a[k * n + j];
                a[k * n + j] = a[pmax * n + j];
                a[pmax * n + j] = t;
            }
        }

        /* Eliminate */
        for (int i = k + 1; i < n; i++) {
            double factor = a[i * n + k] / a[k * n + k];
            a[i * n + k] = factor;
            for (int j = k + 1; j < n; j++) {
                a[i * n + j] -= factor * a[k * n + j];
            }
        }
    }
    return piv;
}

/**
 * @brief Solve LU * x = b with permutation piv.
 */
static void lu_solve(const double *lu, const int *piv, const double *b,
                     int n, double *x) {
    /* Forward substitution: L * y = P * b */
    for (int i = 0; i < n; i++) {
        x[i] = b[piv[i]];
        for (int j = 0; j < i; j++) {
            x[i] -= lu[i * n + j] * x[j];
        }
    }
    /* Back substitution: U * x = y */
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++) {
            x[i] -= lu[i * n + j] * x[j];
        }
        x[i] /= lu[i * n + i];
    }
}

RO_Matrix* ro_matrix_inverse(const RO_Matrix *m) {
    if (!m || m->rows != m->cols) return NULL;
    int n = m->rows;
    RO_Matrix *lu = ro_matrix_create_copy(m);
    if (!lu) return NULL;

    int *piv = lu_decompose(lu->data, n);
    if (!piv) { ro_matrix_free(lu); return NULL; }

    RO_Matrix *inv = ro_matrix_create(n, n);
    if (!inv) { ro_matrix_free(lu); free(piv); return NULL; }

    double *b = (double*)calloc((size_t)n, sizeof(double));
    double *x = (double*)malloc((size_t)n * sizeof(double));
    if (!b || !x) { free(b); free(x); ro_matrix_free(lu); ro_matrix_free(inv); free(piv); return NULL; }

    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) b[i] = 0.0;
        b[j] = 1.0;
        lu_solve(lu->data, piv, b, n, x);
        for (int i = 0; i < n; i++) {
            inv->data[i * n + j] = x[i];
        }
    }

    free(b); free(x);
    ro_matrix_free(lu);
    free(piv);
    return inv;
}

RO_Matrix* ro_matrix_solve(const RO_Matrix *A, const RO_Matrix *B) {
    if (!A || !B || A->rows != A->cols || A->rows != B->rows) return NULL;
    int n = A->rows;
    int nrhs = B->cols;

    RO_Matrix *lu = ro_matrix_create_copy(A);
    if (!lu) return NULL;

    int *piv = lu_decompose(lu->data, n);
    if (!piv) { ro_matrix_free(lu); return NULL; }

    RO_Matrix *X = ro_matrix_create(n, nrhs);
    if (!X) { ro_matrix_free(lu); free(piv); return NULL; }

    double *b = (double*)calloc((size_t)n, sizeof(double));
    double *x = (double*)calloc((size_t)n, sizeof(double));
    if (!b || !x) { free(b); free(x); ro_matrix_free(lu); ro_matrix_free(X); free(piv); return NULL; }

    for (int j = 0; j < nrhs; j++) {
        for (int i = 0; i < n; i++) b[i] = B->data[i * nrhs + j];
        lu_solve(lu->data, piv, b, n, x);
        for (int i = 0; i < n; i++) X->data[i * nrhs + j] = x[i];
    }

    free(b); free(x); ro_matrix_free(lu); free(piv);
    return X;
}

double ro_matrix_det(const RO_Matrix *m) {
    if (!m || m->rows != m->cols) return 0.0;
    int n = m->rows;
    RO_Matrix *lu = ro_matrix_create_copy(m);
    if (!lu) return 0.0;

    int *piv = lu_decompose(lu->data, n);
    if (!piv) { ro_matrix_free(lu); return 0.0; }

    /* det(A) = det(P) * prod(U_ii) = (-1)^swaps * prod(U_ii) */
    int swaps = 0;
    for (int i = 0; i < n; i++) {
        if (piv[i] != i) swaps++;
    }
    swaps /= 2; /* Each swap counted twice in permutation check */

    double det = 1.0;
    for (int i = 0; i < n; i++) {
        det *= lu->data[i * n + i];
    }
    if (swaps % 2 == 1) det = -det;

    ro_matrix_free(lu);
    free(piv);
    return det;
}

int ro_matrix_rank(const RO_Matrix *m) {
    if (!m) return 0;
    int rows = m->rows;
    int cols = m->cols;
    int max_dim = (rows < cols) ? rows : cols;

    /* For square matrices, use LU decomposition */
    if (rows == cols) {
        RO_Matrix *lu = ro_matrix_create_copy(m);
        if (!lu) return 0;
        int *piv = lu_decompose(lu->data, rows);
        if (!piv) { ro_matrix_free(lu); return 0; }
        int rank = 0;
        double tol = 1e-10;
        for (int i = 0; i < rows; i++) {
            if (fabs(lu->data[i * rows + i]) > tol) rank++;
        }
        ro_matrix_free(lu);
        free(piv);
        return rank;
    }

    /* For non-square matrices, use Gaussian elimination with column pivoting */
    /* Copy to working matrix with column-major-like access */
    double *work = (double*)malloc((size_t)rows * cols * sizeof(double));
    if (!work) return 0;
    memcpy(work, m->data, (size_t)rows * cols * sizeof(double));

    int rank = 0;
    int *col_used = (int*)calloc((size_t)cols, sizeof(int));
    if (!col_used) { free(work); return 0; }

    double tol = 1e-10;
    for (int i = 0; i < rows && rank < max_dim; i++) {
        /* Find pivot column */
        int pivot_col = -1;
        double max_val = tol;
        for (int j = 0; j < cols; j++) {
            if (col_used[j]) continue;
            if (fabs(work[i * cols + j]) > max_val) {
                max_val = fabs(work[i * cols + j]);
                pivot_col = j;
            }
        }

        if (pivot_col < 0) {
            /* Try next row */
            continue;
        }

        col_used[pivot_col] = 1;
        rank++;

        /* Eliminate below */
        double pivot_val = work[i * cols + pivot_col];
        for (int r = i + 1; r < rows; r++) {
            double factor = work[r * cols + pivot_col] / pivot_val;
            if (fabs(factor) > 1e-15) {
                for (int j = pivot_col; j < cols; j++) {
                    work[r * cols + j] -= factor * work[i * cols + j];
                }
            }
        }
    }

    free(work);
    free(col_used);
    return rank;
}

/* =========================================================================
 * L3: Cholesky Decomposition (A = L * L', A must be SPD)
 * ========================================================================= */

RO_Matrix* ro_matrix_cholesky(const RO_Matrix *m) {
    if (!m || m->rows != m->cols) return NULL;
    int n = m->rows;
    RO_Matrix *L = ro_matrix_create_zero(n, n);
    if (!L) return NULL;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = m->data[i * n + j];
            for (int k = 0; k < j; k++) {
                sum -= L->data[i * n + k] * L->data[j * n + k];
            }
            if (i == j) {
                if (sum <= 0) { ro_matrix_free(L); return NULL; }
                L->data[i * n + i] = sqrt(sum);
            } else {
                L->data[i * n + j] = sum / L->data[j * n + j];
            }
        }
    }
    return L;
}

/* =========================================================================
 * L5: Lyapunov Equation Solver (Bartels-Stewart method)
 *      A'*X + X*A + Q = 0
 * Simplified direct solver for small matrices (up to 8×8).
 * For general matrices, uses Kronecker product formulation.
 * ========================================================================= */

RO_Matrix* ro_matrix_lyapunov_solve(const RO_Matrix *A, const RO_Matrix *Q) {
    if (!A || !Q || A->rows != A->cols || A->rows != Q->rows || Q->rows != Q->cols)
        return NULL;
    int n = A->rows;

    /* For n ≤ 4, use direct Bartels-Stewart approach:
       Convert to (I⊗A' + A'⊗I) * vec(X) = -vec(Q)
       Solve the n^2 × n^2 linear system */

    if (n > 8) return NULL; /* Too large for this simplified solver */

    int n2 = n * n;
    double *K = (double*)calloc((size_t)n2 * n2, sizeof(double));
    double *b = (double*)malloc((size_t)n2 * sizeof(double));
    if (!K || !b) { free(K); free(b); return NULL; }

    /* Build Kronecker sum: K = I⊗A' + A'⊗I */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            for (int p = 0; p < n; p++) {
                for (int q = 0; q < n; q++) {
                    int row = i * n + j;
                    int col = p * n + q;
                    double val = 0.0;
                    if (i == p) val += A->data[q * n + j]; /* A'(j,q) */
                    if (j == q) val += A->data[p * n + i]; /* A'(i,p) */
                    K[row * n2 + col] = val;
                }
            }
        }
    }

    /* b = -vec(Q), column-major (but Q is row-major, so Q[j][i] = Q[j*n+i]...) */
    /* Actually, we use row-major vec: b[i*n+j] = -Q[i][j] */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            b[i * n + j] = -Q->data[i * n + j];
        }
    }

    /* Solve via Gaussian elimination with partial pivoting */
    int *piv2 = lu_decompose(K, n2);
    if (!piv2) { free(K); free(b); return NULL; }

    double *x = (double*)malloc((size_t)n2 * sizeof(double));
    if (!x) { free(K); free(b); free(piv2); return NULL; }

    lu_solve(K, piv2, b, n2, x);

    RO_Matrix *X = ro_matrix_create(n, n);
    if (X) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                X->data[i * n + j] = x[i * n + j];
            }
        }
    }

    free(K); free(b); free(piv2); free(x);
    return X;
}

/* =========================================================================
 * L1: Vector Operations
 * ========================================================================= */

RO_Vector* ro_vector_create(int size) {
    if (size <= 0) return NULL;
    RO_Vector *v = (RO_Vector*)malloc(sizeof(RO_Vector));
    if (!v) return NULL;
    v->data = (double*)calloc((size_t)size, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    v->size = size;
    return v;
}

RO_Vector* ro_vector_create_from_array(const double *vals, int size) {
    if (!vals || size <= 0) return NULL;
    RO_Vector *v = ro_vector_create(size);
    if (!v) return NULL;
    memcpy(v->data, vals, (size_t)size * sizeof(double));
    return v;
}

RO_Vector* ro_vector_create_copy(const RO_Vector *v) {
    if (!v) return NULL;
    return ro_vector_create_from_array(v->data, v->size);
}

void ro_vector_free(RO_Vector *v) {
    if (v) { free(v->data); free(v); }
}

double ro_vector_get(const RO_Vector *v, int i) {
    if (!v || i < 0 || i >= v->size) return 0.0;
    return v->data[i];
}

void ro_vector_set(RO_Vector *v, int i, double val) {
    if (!v || i < 0 || i >= v->size) return;
    v->data[i] = val;
}

RO_Vector* ro_vector_add(const RO_Vector *a, const RO_Vector *b) {
    if (!a || !b || a->size != b->size) return NULL;
    RO_Vector *r = ro_vector_create(a->size);
    if (!r) return NULL;
    for (int i = 0; i < a->size; i++) {
        r->data[i] = a->data[i] + b->data[i];
    }
    return r;
}

RO_Vector* ro_vector_sub(const RO_Vector *a, const RO_Vector *b) {
    if (!a || !b || a->size != b->size) return NULL;
    RO_Vector *r = ro_vector_create(a->size);
    if (!r) return NULL;
    for (int i = 0; i < a->size; i++) {
        r->data[i] = a->data[i] - b->data[i];
    }
    return r;
}

RO_Vector* ro_vector_scale(const RO_Vector *v, double scalar) {
    if (!v) return NULL;
    RO_Vector *r = ro_vector_create_copy(v);
    if (!r) return NULL;
    for (int i = 0; i < r->size; i++) {
        r->data[i] *= scalar;
    }
    return r;
}

double ro_vector_dot(const RO_Vector *a, const RO_Vector *b) {
    if (!a || !b || a->size != b->size) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < a->size; i++) {
        sum += a->data[i] * b->data[i];
    }
    return sum;
}

double ro_vector_norm(const RO_Vector *v) {
    if (!v) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < v->size; i++) {
        double x = v->data[i];
        sum += x * x;
    }
    return sqrt(sum);
}

RO_Vector* ro_matrix_vec_mult(const RO_Matrix *A, const RO_Vector *v) {
    if (!A || !v || A->cols != v->size) return NULL;
    RO_Vector *r = ro_vector_create(A->rows);
    if (!r) return NULL;
    for (int i = 0; i < A->rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->cols; j++) {
            sum += A->data[i * A->cols + j] * v->data[j];
        }
        r->data[i] = sum;
    }
    return r;
}

void ro_vector_print(const RO_Vector *v, const char *name) {
    if (!v) { printf("%s = NULL\n", name ? name : "vector"); return; }
    printf("%s (%d): [", name ? name : "vector", v->size);
    for (int i = 0; i < v->size; i++) {
        printf("%10.6f%s", v->data[i], (i < v->size - 1) ? ", " : "");
    }
    printf("]\n");
}

/* =========================================================================
 * L5: Eigenvalue Computation via simple QR algorithm
 * For small matrices (n ≤ 50), computes eigenvalues of a real matrix.
 * Returns 0 on success, -1 on failure.
 * ========================================================================= */

/**
 * @brief Compute eigenvalues of a real matrix using the QR algorithm
 * with Hessenberg reduction and double-shift for real arithmetic.
 *
 * Complex eigenvalues are returned as pairs in real[] and imag[].
 */
static void hessenberg_reduce(double *H, int n) {
    for (int k = 0; k < n - 2; k++) {
        /* Compute Householder reflector for column k below subdiagonal */
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++) {
            sigma += H[i * n + k] * H[i * n + k];
        }
        if (fabs(sigma) < 1e-15) continue;

        double x0 = H[(k + 1) * n + k];
        double alpha = (x0 > 0) ? -sqrt(sigma) : sqrt(sigma);
        double beta = sigma - x0 * alpha;
        H[(k + 1) * n + k] = x0 - alpha;

        /* Apply reflector from right: H = H * (I - beta*v*v') */
        for (int j = k + 1; j < n; j++) {
            double sum = 0.0;
            for (int i = k + 1; i < n; i++) {
                sum += H[i * n + k] * H[i * n + j];
            }
            sum /= beta;
            for (int i = k + 1; i < n; i++) {
                H[i * n + j] -= sum * H[i * n + k];
            }
        }

        /* Apply reflector from left: H = (I - beta*v*v') * H */
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = k + 1; j < n; j++) {
                sum += H[i * n + j] * H[(j) * n + k]; /* Note: j*stride+k */
            }
            sum /= beta;
            for (int j = k + 1; j < n; j++) {
                H[i * n + j] -= sum * H[(j) * n + k];
            }
        }

        /* Restore */
        H[(k + 1) * n + k] = alpha;
    }
}

/**
 * @brief QR step with Wilkinson shift for Hessenberg matrix
 */
static void qr_step(double *H, int n, int start, int end) {
    double shift = H[end * n + end];
    /* Use Wilkinson shift: eigenvalue of trailing 2×2 closest to H[end][end] */
    if (end > start) {
        double a = H[(end - 1) * n + (end - 1)];
        double b = H[(end - 1) * n + end];
        double c = H[end * n + (end - 1)];
        double d = H[end * n + end];
        double trace = a + d;
        double det = a * d - b * c;
        double disc = trace * trace - 4.0 * det;
        if (disc >= 0) {
            double s1 = (trace + sqrt(disc)) / 2.0;
            double s2 = (trace - sqrt(disc)) / 2.0;
            shift = (fabs(s1 - d) < fabs(s2 - d)) ? s1 : s2;
        }
    }

    /* Implicit shifted QR */
    double x = H[start * n + start] - shift;
    double y = H[(start + 1) * n + start];

    for (int k = start; k < end; k++) {
        /* Compute Givens rotation to annihilate y */
        double r = hypot(x, y);
        double c = x / r;
        double s = y / r;

        /* Apply from left: rows k and k+1 */
        for (int j = k; j < n; j++) {
            double t1 = H[k * n + j];
            double t2 = H[(k + 1) * n + j];
            H[k * n + j] = c * t1 + s * t2;
            H[(k + 1) * n + j] = -s * t1 + c * t2;
        }

        /* Apply from right: columns k and k+1 */
        for (int i = 0; i <= (k + 1 < n - 1 ? k + 1 : n - 1); i++) {
            double t1 = H[i * n + k];
            double t2 = H[i * n + (k + 1)];
            H[i * n + k] = c * t1 + s * t2;
            H[i * n + (k + 1)] = -s * t1 + c * t2;
        }

        if (k < end - 1) {
            x = H[(k + 1) * n + k];
            y = H[(k + 2) * n + k];
        }
    }
}

/**
 * @brief Extract eigenvalues from Hessenberg matrix.
 * Real eigenvalues come from diagonal; complex pairs from 2×2 blocks.
 */
static void extract_eigenvalues(double *H, int n, double *real, double *imag) {
    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(H[(i + 1) * n + i]) > 1e-10) {
            /* 2×2 block: [a b; c d] */
            double a = H[i * n + i];
            double b = H[i * n + (i + 1)];
            double c = H[(i + 1) * n + i];
            double d = H[(i + 1) * n + (i + 1)];
            double trace = a + d;
            double det = a * d - b * c;
            double disc = trace * trace - 4.0 * det;
            if (disc < 0) {
                real[i] = real[i + 1] = trace / 2.0;
                imag[i] = sqrt(-disc) / 2.0;
                imag[i + 1] = -sqrt(-disc) / 2.0;
            } else {
                real[i] = (trace + sqrt(disc)) / 2.0;
                imag[i] = 0.0;
                real[i + 1] = (trace - sqrt(disc)) / 2.0;
                imag[i + 1] = 0.0;
            }
            i += 2;
        } else {
            real[i] = H[i * n + i];
            imag[i] = 0.0;
            i++;
        }
    }
}

int ro_matrix_eigenvalues(const RO_Matrix *A, double *real, double *imag) {
    if (!A || A->rows != A->cols || !real || !imag) return -1;
    int n = A->rows;
    if (n <= 0 || n > 50) return -1;

    /* Direct formula for 2×2 matrices */
    if (n == 2) {
        double a = A->data[0], b = A->data[1];
        double c = A->data[2], d = A->data[3];
        double trace = a + d;
        double det = a * d - b * c;
        double disc = trace * trace - 4.0 * det;
        if (disc >= 0) {
            real[0] = (trace + sqrt(disc)) / 2.0;
            real[1] = (trace - sqrt(disc)) / 2.0;
            imag[0] = 0.0;
            imag[1] = 0.0;
        } else {
            real[0] = real[1] = trace / 2.0;
            imag[0] = sqrt(-disc) / 2.0;
            imag[1] = -sqrt(-disc) / 2.0;
        }
        return 0;
    }

    /* Copy to H */
    double *H = (double*)malloc((size_t)n * n * sizeof(double));
    if (!H) return -1;
    memcpy(H, A->data, (size_t)n * n * sizeof(double));

    /* Reduce to Hessenberg */
    hessenberg_reduce(H, n);

    /* QR iterations */
    for (int iter = 0; iter < 200; iter++) {
        /* Check for deflation */
        int all_converged = 1;
        for (int i = n - 1; i > 0; i--) {
            if (fabs(H[i * n + (i - 1)]) > 1e-12) {
                all_converged = 0;
                /* Find active block */
                int end = i;
                int start = end - 1;
                while (start > 0 && fabs(H[start * n + (start - 1)]) > 1e-12) {
                    start--;
                }
                qr_step(H, n, start, end);
                break;
            }
        }
        if (all_converged) break;
    }

    extract_eigenvalues(H, n, real, imag);
    free(H);
    return 0;
}

/* =========================================================================
 * Observability Utilities (used by types.h)
 * ========================================================================= */

RO_Matrix* ro_observability_matrix(const RO_Matrix *A, const RO_Matrix *C) {
    if (!A || !C || A->rows != A->cols || A->rows != C->cols) return NULL;
    int n = A->rows;
    int p = C->rows;
    RO_Matrix *O = ro_matrix_create(p * n, n);
    if (!O) return NULL;

    /* First block: O[0:p, :] = C */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < n; j++) {
            O->data[i * n + j] = C->data[i * n + j];
        }
    }

    /* CA^k blocks */
    RO_Matrix *Ak = ro_matrix_create_identity(n);
    for (int k = 1; k < n; k++) {
        RO_Matrix *Ak_next = ro_matrix_mult(Ak, A);
        ro_matrix_free(Ak);
        Ak = Ak_next;
        if (!Ak) break;

        RO_Matrix *CAk = ro_matrix_mult(C, Ak);
        if (!CAk) break;

        for (int i = 0; i < p; i++) {
            for (int j = 0; j < n; j++) {
                O->data[(k * p + i) * n + j] = CAk->data[i * n + j];
            }
        }
        ro_matrix_free(CAk);
    }
    ro_matrix_free(Ak);
    return O;
}

bool ro_is_observable(const RO_Matrix *A, const RO_Matrix *C) {
    RO_Matrix *O = ro_observability_matrix(A, C);
    if (!O) return false;
    int rank = ro_matrix_rank(O);
    int n = A->rows;
    ro_matrix_free(O);
    return rank == n;
}

bool ro_is_detectable(const RO_Matrix *A, const RO_Matrix *C) {
    if (!A || !C) return false;
    int n = A->rows;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return false; }

    if (ro_matrix_eigenvalues(A, real, imag) != 0) {
        free(real); free(imag);
        return ro_is_observable(A, C); /* Fallback */
    }

    /* Check PBH for each unstable eigenvalue */
    for (int k = 0; k < n; k++) {
        if (real[k] >= 0) {
            /* Build [λI - A; C] */
            RO_Matrix *M = ro_matrix_create(n + C->rows, n);
            if (!M) continue;
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double val = -A->data[i * n + j];
                    if (i == j) val += real[k];
                    M->data[i * n + j] = val;
                }
            }
            for (int i = 0; i < C->rows; i++) {
                for (int j = 0; j < n; j++) {
                    M->data[(n + i) * n + j] = C->data[i * n + j];
                }
            }
            int rank = ro_matrix_rank(M);
            ro_matrix_free(M);
            if (rank < n) { free(real); free(imag); return false; }
        }
    }
    free(real); free(imag);
    return true;
}

RO_Matrix* ro_observability_gramian(const RO_Matrix *A, const RO_Matrix *C) {
    if (!A || !C) return NULL;
    /* Wo solves: A'*Wo + Wo*A + C'*C = 0 */
    RO_Matrix *Ct = ro_matrix_transpose(C);
    RO_Matrix *CtC = ro_matrix_mult(Ct, C);
    ro_matrix_free(Ct);
    /* Solve: A'*Wo + Wo*A + C'*C = 0 via Lyapunov solver */
    RO_Matrix *Wo = ro_matrix_lyapunov_solve(A, CtC);
    ro_matrix_free(CtC);
    return Wo;
}

int ro_observability_index(const RO_Matrix *A, const RO_Matrix *C) {
    if (!A || !C || A->rows != A->cols || A->rows != C->cols) return -1;
    int n = A->rows;
    int p = C->rows;

    RO_Matrix *Ak = ro_matrix_create_identity(n);
    RO_Matrix *O = ro_matrix_create(p, n);
    /* Start with C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            O->data[i * n + j] = C->data[i * n + j];

    int index = 1;
    int current_rank = ro_matrix_rank(O);
    if (current_rank == n) { ro_matrix_free(Ak); ro_matrix_free(O); return index; }

    while (current_rank < n && index < n) {
        RO_Matrix *Ak_new = ro_matrix_mult(Ak, A);
        ro_matrix_free(Ak);
        Ak = Ak_new;
        RO_Matrix *CAk = ro_matrix_mult(C, Ak);
        if (!CAk) break;

        /* Augment O */
        RO_Matrix *O_new = ro_matrix_create((index + 1) * p, n);
        for (int r = 0; r < index * p; r++)
            for (int j = 0; j < n; j++)
                O_new->data[r * n + j] = O->data[r * n + j];
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O_new->data[(index * p + i) * n + j] = CAk->data[i * n + j];
        ro_matrix_free(O);
        O = O_new;
        ro_matrix_free(CAk);
        index++;
        current_rank = ro_matrix_rank(O);
        if (current_rank == n) { ro_matrix_free(Ak); ro_matrix_free(O); return index; }
    }
    ro_matrix_free(Ak);
    ro_matrix_free(O);
    return (current_rank == n) ? index : -1;
}

/* =========================================================================
 * L4: PBH Observability Tests
 * ========================================================================= */

bool ro_pbh_observability_test(const RO_Matrix *A, const RO_Matrix *C) {
    if (!A || !C || A->rows != A->cols || A->rows != C->cols) return false;
    int n = A->rows;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    if (!real || !imag) { free(real); free(imag); return false; }
    if (ro_matrix_eigenvalues(A, real, imag) != 0) {
        free(real); free(imag);
        return ro_is_observable(A, C);
    }
    for (int k = 0; k < n; k++) {
        RO_Matrix *M = ro_matrix_create(n + C->rows, n);
        if (!M) continue;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double val = -A->data[i * n + j];
                if (i == j) val += real[k];
                M->data[i * n + j] = val;
            }
        }
        for (int i = 0; i < C->rows; i++) {
            for (int j = 0; j < n; j++) {
                M->data[(n + i) * n + j] = C->data[i * n + j];
            }
        }
        int rank = ro_matrix_rank(M);
        ro_matrix_free(M);
        if (rank < n) { free(real); free(imag); return false; }
    }
    free(real); free(imag);
    return true;
}

bool ro_pbh_reduced_observability_test(const StatePartition *sys) {
    if (!sys || !sys->A22 || !sys->A12) return false;
    return ro_pbh_observability_test(sys->A22, sys->A12);
}
