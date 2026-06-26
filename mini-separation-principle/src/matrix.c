/**
 * @file matrix.c
 * @brief Dense matrix implementation — core linear algebra for control theory
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Matrix data type, element access, identity, determinant, trace
 *   L3: Linear space operations, matrix arithmetic, transpose
 *   L5: LU decomposition with partial pivoting, linear system solver
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Horn & Johnson, Matrix Analysis (2nd Ed, 2012)
 */

#include "matrix.h"
#include "vector.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * L1: Matrix Lifecycle
 * ========================================================================= */

Matrix *matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    Matrix *m = (Matrix *)malloc(sizeof(Matrix));
    if (!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->data = (double *)calloc((size_t)rows * cols, sizeof(double));
    if (!m->data) {
        free(m);
        return NULL;
    }
    m->owns_data = 1;
    return m;
}

Matrix *matrix_create_from_data(int rows, int cols, double *data, int owns) {
    if (rows <= 0 || cols <= 0 || !data) return NULL;
    Matrix *m = (Matrix *)malloc(sizeof(Matrix));
    if (!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->data = data;
    m->owns_data = owns;
    return m;
}

Matrix *matrix_create_copy(const Matrix *m) {
    if (!m) return NULL;
    Matrix *copy = matrix_create(m->rows, m->cols);
    if (!copy) return NULL;
    size_t n = (size_t)m->rows * m->cols;
    memcpy(copy->data, m->data, n * sizeof(double));
    return copy;
}

Matrix *matrix_create_identity(int n) {
    if (n <= 0) return NULL;
    Matrix *I = matrix_create(n, n);
    if (!I) return NULL;
    for (int i = 0; i < n; i++) {
        I->data[i * n + i] = 1.0;
    }
    return I;
}

Matrix *matrix_create_zero(int n) {
    return matrix_create(n, n);
}

void matrix_free(Matrix *m) {
    if (!m) return;
    if (m->owns_data && m->data) {
        free(m->data);
    }
    free(m);
}

/* =========================================================================
 * L1: Element Access
 * ========================================================================= */

double matrix_get(const Matrix *m, int row, int col) {
    return m->data[row * m->cols + col];
}

void matrix_set(Matrix *m, int row, int col, double value) {
    m->data[row * m->cols + col] = value;
}

double *matrix_ref(Matrix *m, int row, int col) {
    return &m->data[row * m->cols + col];
}

/* =========================================================================
 * L1: Matrix Properties
 * ========================================================================= */

int matrix_is_square(const Matrix *m) {
    return m && m->rows == m->cols;
}

int matrix_is_symmetric(const Matrix *m, double tol) {
    if (!matrix_is_square(m)) return 0;
    int n = m->rows;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (fabs(matrix_get(m, i, j) - matrix_get(m, j, i)) > tol) {
                return 0;
            }
        }
    }
    return 1;
}

int matrix_rows(const Matrix *m) { return m ? m->rows : 0; }
int matrix_cols(const Matrix *m) { return m ? m->cols : 0; }

Matrix *matrix_submatrix(const Matrix *m, int r0, int c0, int rows, int cols) {
    if (!m || r0 < 0 || c0 < 0 || rows < 1 || cols < 1) return NULL;
    if (r0 + rows > m->rows || c0 + cols > m->cols) return NULL;
    Matrix *sub = matrix_create(rows, cols);
    if (!sub) return NULL;
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            sub->data[i * cols + j] = m->data[(r0 + i) * m->cols + (c0 + j)];
        }
    }
    return sub;
}

void matrix_fill(Matrix *m, double value) {
    if (!m) return;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++) m->data[i] = value;
}

/* =========================================================================
 * L3: Matrix Arithmetic
 * ========================================================================= */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    if (A->rows != B->rows || A->cols != B->cols) return -1;
    if (C->rows != A->rows || C->cols != A->cols) return -1;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) {
        C->data[i] = A->data[i] + B->data[i];
    }
    return 0;
}

int matrix_subtract(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    if (A->rows != B->rows || A->cols != B->cols) return -1;
    if (C->rows != A->rows || C->cols != A->cols) return -1;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) {
        C->data[i] = A->data[i] - B->data[i];
    }
    return 0;
}

int matrix_multiply(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    if (A->cols != B->rows) return -1;
    if (C->rows != A->rows || C->cols != B->cols) return -1;
    int m = A->rows, k = A->cols, n = B->cols;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                sum += A->data[i * k + p] * B->data[p * n + j];
            }
            C->data[i * n + j] = sum;
        }
    }
    return 0;
}

int matrix_scale(const Matrix *A, double alpha, Matrix *C) {
    if (!A || !C) return -1;
    if (C->rows != A->rows || C->cols != A->cols) return -1;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) {
        C->data[i] = alpha * A->data[i];
    }
    return 0;
}

int matrix_transpose(const Matrix *A, Matrix *C) {
    if (!A || !C) return -1;
    if (C->rows != A->cols || C->cols != A->rows) return -1;
    for (int i = 0; i < A->rows; i++) {
        for (int j = 0; j < A->cols; j++) {
            C->data[j * C->cols + i] = A->data[i * A->cols + j];
        }
    }
    return 0;
}

int matrix_transpose_inplace(Matrix *A) {
    if (!A || !matrix_is_square(A)) return -1;
    int n = A->rows;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double tmp = A->data[i * n + j];
            A->data[i * n + j] = A->data[j * n + i];
            A->data[j * n + i] = tmp;
        }
    }
    return 0;
}

double matrix_trace(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    double tr = 0.0;
    int n = A->rows;
    for (int i = 0; i < n; i++) {
        tr += A->data[i * n + i];
    }
    return tr;
}

double matrix_determinant(Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    int n = A->rows;
    Matrix *LU = matrix_create_copy(A);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    if (!LU || !pivots) {
        matrix_free(LU);
        free(pivots);
        return 0.0;
    }
    if (matrix_lu_decomposition(LU, pivots) != 0) {
        matrix_free(LU);
        free(pivots);
        return 0.0;
    }
    /* det(A) = det(P)^(-1) * prod(diag(U)) = sign * prod(LU diagonal)
     * Count inversions in pivot permutation to get sign */
    double det = 1.0;
    for (int i = 0; i < n; i++) {
        det *= LU->data[i * n + i];
    }
    /* Count inversions: for each pair i<j, if piv[i] > piv[j], swap count increases */
    int n_inversions = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (pivots[i] > pivots[j]) n_inversions++;
        }
    }
    if (n_inversions % 2 == 1) det = -det;
    matrix_free(LU);
    free(pivots);
    return det;
}

/* =========================================================================
 * L1: Matrix Norms
 * ========================================================================= */

double matrix_norm_frobenius(const Matrix *A) {
    if (!A) return 0.0;
    double sum_sq = 0.0;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) {
        sum_sq += A->data[i] * A->data[i];
    }
    return sqrt(sum_sq);
}

double matrix_norm_inf(const Matrix *A) {
    if (!A) return 0.0;
    double max_sum = 0.0;
    for (int i = 0; i < A->rows; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < A->cols; j++) {
            row_sum += fabs(A->data[i * A->cols + j]);
        }
        if (row_sum > max_sum) max_sum = row_sum;
    }
    return max_sum;
}

double matrix_norm_1(const Matrix *A) {
    if (!A) return 0.0;
    double max_sum = 0.0;
    for (int j = 0; j < A->cols; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < A->rows; i++) {
            col_sum += fabs(A->data[i * A->cols + j]);
        }
        if (col_sum > max_sum) max_sum = col_sum;
    }
    return max_sum;
}

double matrix_cond_estimate(const Matrix *A) {
    /* Condition number estimate using 1-norm: cond_1(A) = ||A||_1 * ||A^{-1}||_1 */
    if (!A || !matrix_is_square(A)) return -1.0;
    Matrix *Ainv = matrix_create(A->rows, A->cols);
    Matrix *Acopy = matrix_create_copy(A);
    if (!Ainv || !Acopy) {
        matrix_free(Ainv); matrix_free(Acopy);
        return -1.0;
    }
    if (matrix_inverse(Acopy, Ainv) != 0) {
        matrix_free(Ainv); matrix_free(Acopy);
        return INFINITY;
    }
    double cond = matrix_norm_1(A) * matrix_norm_1(Ainv);
    matrix_free(Ainv);
    matrix_free(Acopy);
    return cond;
}

/* =========================================================================
 * L5: LU Decomposition with Partial Pivoting
 * ========================================================================= */

int matrix_lu_decomposition(Matrix *A, int *pivots) {
    if (!A || !pivots || !matrix_is_square(A)) return -1;
    int n = A->rows;
    double *a = A->data;

    /* Initialize pivot array */
    for (int i = 0; i < n; i++) pivots[i] = i;

    for (int k = 0; k < n; k++) {
        /* Partial pivoting: find largest element in column k */
        double max_val = 0.0;
        int max_row = k;
        for (int i = k; i < n; i++) {
            double abs_val = fabs(a[i * n + k]);
            if (abs_val > max_val) {
                max_val = abs_val;
                max_row = i;
            }
        }
        if (max_val < 1e-15) {
            return -1; /* Singular matrix */
        }

        /* Swap rows */
        if (max_row != k) {
            int tmp_pivot = pivots[k];
            pivots[k] = pivots[max_row];
            pivots[max_row] = tmp_pivot;
            for (int j = 0; j < n; j++) {
                double tmp = a[k * n + j];
                a[k * n + j] = a[max_row * n + j];
                a[max_row * n + j] = tmp;
            }
        }

        /* Compute multipliers and update trailing submatrix */
        for (int i = k + 1; i < n; i++) {
            a[i * n + k] /= a[k * n + k];  /* L_{ik} */
            for (int j = k + 1; j < n; j++) {
                a[i * n + j] -= a[i * n + k] * a[k * n + j];
            }
        }
    }
    return 0;
}

int matrix_lu_solve(const Matrix *LU, const int *pivots, Vector *b) {
    if (!LU || !pivots || !b) return -1;
    int n = LU->rows;
    if (b->size != n || !matrix_is_square(LU)) return -1;

    /* Apply permutation P to b.
     * pivots[i] = original row index now at position i.
     * So: b_perm[i] = b_original[pivots[i]] */
    double *b_copy = (double *)malloc((size_t)n * sizeof(double));
    if (!b_copy) return -1;
    for (int i = 0; i < n; i++) b_copy[i] = b->data[pivots[i]];
    memcpy(b->data, b_copy, (size_t)n * sizeof(double));
    free(b_copy);

    /* Forward substitution: solve L y = P*b (L has unit diagonal) */
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < i; j++) {
            sum += LU->data[i * n + j] * b->data[j];
        }
        b->data[i] -= sum;  /* L_ii = 1 */
    }

    /* Back substitution: solve U x = y */
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += LU->data[i * n + j] * b->data[j];
        }
        b->data[i] = (b->data[i] - sum) / LU->data[i * n + i];
    }
    return 0;
}

int matrix_solve(Matrix *A, Vector *b, Vector *x) {
    if (!A || !b || !x) return -1;
    if (!matrix_is_square(A) || b->size != A->rows || x->size != A->rows) return -2;

    Matrix *LU = matrix_create_copy(A);
    int *pivots = (int *)malloc((size_t)A->rows * sizeof(int));
    if (!LU || !pivots) {
        matrix_free(LU); free(pivots);
        return -1;
    }

    if (matrix_lu_decomposition(LU, pivots) != 0) {
        matrix_free(LU); free(pivots);
        return -1;
    }

    /* Copy b to x, then solve in-place */
    for (int i = 0; i < b->size; i++) x->data[i] = b->data[i];

    if (matrix_lu_solve(LU, pivots, x) != 0) {
        matrix_free(LU); free(pivots);
        return -1;
    }

    matrix_free(LU);
    free(pivots);
    return 0;
}

int matrix_inverse(Matrix *A, Matrix *Ainv) {
    if (!A || !Ainv || !matrix_is_square(A)) return -1;
    int n = A->rows;
    if (Ainv->rows != n || Ainv->cols != n) return -1;

    Matrix *LU = matrix_create_copy(A);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    if (!LU || !pivots) {
        matrix_free(LU); free(pivots);
        return -1;
    }
    if (matrix_lu_decomposition(LU, pivots) != 0) {
        matrix_free(LU); free(pivots);
        return -1;
    }

    /* Solve A * X_i = e_i for each column i */
    Vector *b = (Vector *)malloc(sizeof(Vector));
    b->size = n;
    b->data = (double *)malloc((size_t)n * sizeof(double));
    b->owns_data = 1;

    for (int col = 0; col < n; col++) {
        /* Set b = e_col */
        for (int i = 0; i < n; i++) b->data[i] = (i == col) ? 1.0 : 0.0;
        matrix_lu_solve(LU, pivots, b);
        for (int i = 0; i < n; i++) {
            Ainv->data[i * n + col] = b->data[i];
        }
    }

    free(b->data);
    free(b);
    matrix_free(LU);
    free(pivots);
    return 0;
}

/* =========================================================================
 * L3: Matrix-Vector Operations
 * ========================================================================= */

int matrix_vector_multiply(const Matrix *A, const Vector *x, Vector *y) {
    if (!A || !x || !y) return -1;
    if (A->cols != x->size || y->size != A->rows) return -1;
    for (int i = 0; i < A->rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->cols; j++) {
            sum += A->data[i * A->cols + j] * x->data[j];
        }
        y->data[i] = sum;
    }
    return 0;
}

int matrix_vector_multiply_transpose(const Matrix *A, const Vector *x, Vector *y) {
    if (!A || !x || !y) return -1;
    if (A->rows != x->size || y->size != A->cols) return -1;
    for (int i = 0; i < A->cols; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->rows; j++) {
            sum += A->data[j * A->cols + i] * x->data[j];
        }
        y->data[i] = sum;
    }
    return 0;
}

/* =========================================================================
 * L1/L5: Special Matrix Operations
 * ========================================================================= */

int matrix_charpoly(Matrix *A, double *coeffs) {
    /**
     * Leverrier-Faddeev algorithm for characteristic polynomial.
     * Given A (n×n), compute coefficients of:
     *   p(λ) = λ^n + c_1 λ^{n-1} + ... + c_n
     * where p(λ) = det(λI - A).
     *
     * Algorithm: B_1 = A, c_1 = -tr(B_1)
     *   B_k = A (B_{k-1} + c_{k-1} I)
     *   c_k = -tr(B_k) / k
     */
    if (!A || !coeffs || !matrix_is_square(A)) return -1;
    int n = A->rows;
    Matrix *B = matrix_create_copy(A);
    Matrix *tmp = matrix_create(n, n);
    if (!B || !tmp) { matrix_free(B); matrix_free(tmp); return -1; }

    coeffs[0] = 1.0;
    for (int k = 1; k <= n; k++) {
        coeffs[k] = -matrix_trace(B) / (double)k;
        if (k < n) {
            /* B_next = A * (B + c_k * I) */
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double val = B->data[i * n + j];
                    if (i == j) val += coeffs[k];
                    tmp->data[i * n + j] = val;
                }
            }
            matrix_multiply(A, tmp, B);
        }
    }
    matrix_free(B);
    matrix_free(tmp);
    return 0;
}

int matrix_poly_eval(const Matrix *A, const double *coeffs, int deg, Matrix *result) {
    /* Horner method: p(A) = coeffs[0]*A^deg + coeffs[1]*A^{deg-1} + ... + coeffs[deg]*I
     * Equivalent to: result = (...((coeffs[0]*A + coeffs[1]*I)*A + ...) + coeffs[deg]*I
     * Algorithm: result = coeffs[0]*I; then for k=1..deg: result = A*result + coeffs[k]*I */
    if (!A || !coeffs || !result || deg < 0) return -1;
    if (!matrix_is_square(A) || !matrix_is_square(result)) return -1;
    int n = A->rows;

    Matrix *tmp = matrix_create(n, n);
    if (!tmp) return -1;

    /* result = coeffs[0] * I */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            result->data[i * n + j] = (i == j) ? coeffs[0] : 0.0;
        }
    }

    for (int k = 1; k <= deg; k++) {
        /* result = A * result + coeffs[k] * I */
        matrix_multiply(A, result, tmp);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                result->data[i * n + j] = tmp->data[i * n + j];
                if (i == j) result->data[i * n + j] += coeffs[k];
            }
        }
    }

    matrix_free(tmp);
    return 0;
}

int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C) {
    /* C = A ⊗ B, C is (ma*mb) x (na*nb) */
    if (!A || !B || !C) return -1;
    int ma = A->rows, na = A->cols;
    int mb = B->rows, nb = B->cols;
    if (C->rows != ma * mb || C->cols != na * nb) return -1;

    for (int i = 0; i < ma; i++) {
        for (int j = 0; j < na; j++) {
            double a_ij = A->data[i * na + j];
            for (int p = 0; p < mb; p++) {
                for (int q = 0; q < nb; q++) {
                    int row = i * mb + p;
                    int col = j * nb + q;
                    C->data[row * C->cols + col] = a_ij * B->data[p * nb + q];
                }
            }
        }
    }
    return 0;
}

Vector *matrix_vectorize(const Matrix *A) {
    if (!A) return NULL;
    int m = A->rows, n = A->cols;
    Vector *v = vector_create(m * n);
    if (!v) return NULL;
    /* Column-major: stack columns */
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < m; i++) {
            v->data[j * m + i] = A->data[i * n + j];
        }
    }
    return v;
}

Matrix *matrix_unvectorize(const Vector *v, int rows, int cols) {
    if (!v || v->size != rows * cols) return NULL;
    Matrix *M = matrix_create(rows, cols);
    if (!M) return NULL;
    /* Column-major fill */
    for (int j = 0; j < cols; j++) {
        for (int i = 0; i < rows; i++) {
            M->data[i * cols + j] = v->data[j * rows + i];
        }
    }
    return M;
}

/* =========================================================================
 * Utility
 * ========================================================================= */

void matrix_print(const Matrix *m, const char *label) {
    matrix_fprint(stdout, m, label);
}

void matrix_fprint(FILE *fp, const Matrix *m, const char *label) {
    if (!m) { fprintf(fp, "%s: (null)\n", label); return; }
    fprintf(fp, "%s [%d x %d]:\n", label, m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        fprintf(fp, "  ");
        for (int j = 0; j < m->cols; j++) {
            fprintf(fp, "%12.6f ", m->data[i * m->cols + j]);
        }
        fprintf(fp, "\n");
    }
}

int matrix_equal(const Matrix *A, const Matrix *B, double tol) {
    if (!A || !B) return 0;
    if (A->rows != B->rows || A->cols != B->cols) return 0;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) {
        if (fabs(A->data[i] - B->data[i]) > tol) return 0;
    }
    return 1;
}
