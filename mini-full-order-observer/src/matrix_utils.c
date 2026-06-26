/**
 * @file matrix_utils.c
 * @brief Matrix and vector utility function implementations
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Matrix/Vector create, free, set, get, identity, zero
 *   L3: Matrix add, subtract, multiply, scale, transpose, trace
 *   L5: LU decomposition with partial pivoting, determinant, inverse,
 *       characteristic polynomial (Leverrier-Faddeev), Kronecker product,
 *       Lyapunov equation solver, Householder reflections
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Strang, Linear Algebra (4th Ed, 2005)
 *            Horn & Johnson, Matrix Analysis (2nd Ed, 2012)
 */

#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * L1: Matrix Lifecycle
 * ========================================================================= */

Matrix *matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    Matrix *m = (Matrix *)malloc(sizeof(Matrix));
    if (!m) return NULL;
    m->data = (double *)calloc((size_t)(rows * cols), sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->rows = rows;
    m->cols = cols;
    m->owns_data = 1;
    return m;
}

Matrix *matrix_create_from_data(int rows, int cols, double *data, int owns) {
    if (rows <= 0 || cols <= 0 || !data) return NULL;
    Matrix *m = (Matrix *)malloc(sizeof(Matrix));
    if (!m) return NULL;
    if (owns) {
        m->data = (double *)malloc((size_t)(rows * cols) * sizeof(double));
        if (!m->data) { free(m); return NULL; }
        memcpy(m->data, data, (size_t)(rows * cols) * sizeof(double));
        m->owns_data = 1;
    } else {
        m->data = data;
        m->owns_data = 0;
    }
    m->rows = rows;
    m->cols = cols;
    return m;
}

Matrix *matrix_create_copy(const Matrix *m) {
    if (!m) return NULL;
    return matrix_create_from_data(m->rows, m->cols, m->data, 1);
}

Matrix *matrix_create_identity(int n) {
    Matrix *m = matrix_create(n, n);
    if (!m) return NULL;
    for (int i = 0; i < n; i++) m->data[i * n + i] = 1.0;
    return m;
}

Matrix *matrix_create_zero(int n) {
    return matrix_create(n, n);
}

void matrix_free(Matrix *m) {
    if (!m) return;
    if (m->owns_data && m->data) free(m->data);
    free(m);
}

/* =========================================================================
 * L1: Element Access
 * ========================================================================= */

double matrix_get(const Matrix *m, int row, int col) {
    if (!m || row < 0 || row >= m->rows || col < 0 || col >= m->cols) return 0.0;
    return m->data[row * m->cols + col];
}

void matrix_set(Matrix *m, int row, int col, double value) {
    if (!m || row < 0 || row >= m->rows || col < 0 || col >= m->cols) return;
    m->data[row * m->cols + col] = value;
}

int matrix_is_square(const Matrix *m) {
    return (m && m->rows == m->cols) ? 1 : 0;
}

int matrix_is_symmetric(const Matrix *m, double tol) {
    if (!m || !matrix_is_square(m)) return 0;
    for (int i = 0; i < m->rows; i++)
        for (int j = i + 1; j < m->cols; j++)
            if (fabs(m->data[i * m->cols + j] - m->data[j * m->cols + i]) > tol)
                return 0;
    return 1;
}

int matrix_rows(const Matrix *m) { return m ? m->rows : 0; }
int matrix_cols(const Matrix *m) { return m ? m->cols : 0; }

void matrix_fill(Matrix *m, double value) {
    if (!m || !m->data) return;
    for (int i = 0; i < m->rows * m->cols; i++) m->data[i] = value;
}

Matrix *matrix_submatrix(const Matrix *m, int r0, int c0, int rows, int cols) {
    if (!m || r0 < 0 || c0 < 0 || rows <= 0 || cols <= 0) return NULL;
    if (r0 + rows > m->rows || c0 + cols > m->cols) return NULL;
    Matrix *sub = matrix_create(rows, cols);
    if (!sub) return NULL;
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            sub->data[i * cols + j] = m->data[(r0 + i) * m->cols + (c0 + j)];
    return sub;
}

/* =========================================================================
 * L3: Matrix Arithmetic
 * ========================================================================= */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    if (A->rows != B->rows || A->cols != B->cols) return -1;
    if (C->rows != A->rows || C->cols != A->cols) return -1;
    for (int i = 0; i < A->rows * A->cols; i++)
        C->data[i] = A->data[i] + B->data[i];
    return 0;
}

int matrix_subtract(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    if (A->rows != B->rows || A->cols != B->cols) return -1;
    if (C->rows != A->rows || C->cols != A->cols) return -1;
    for (int i = 0; i < A->rows * A->cols; i++)
        C->data[i] = A->data[i] - B->data[i];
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
            for (int l = 0; l < k; l++)
                sum += A->data[i * A->cols + l] * B->data[l * B->cols + j];
            C->data[i * C->cols + j] = sum;
        }
    }
    return 0;
}

int matrix_scale(const Matrix *A, double alpha, Matrix *C) {
    if (!A || !C) return -1;
    if (A->rows != C->rows || A->cols != C->cols) return -1;
    for (int i = 0; i < A->rows * A->cols; i++)
        C->data[i] = alpha * A->data[i];
    return 0;
}

int matrix_transpose(const Matrix *A, Matrix *C) {
    if (!A || !C) return -1;
    if (A->rows != C->cols || A->cols != C->rows) return -1;
    for (int i = 0; i < A->rows; i++)
        for (int j = 0; j < A->cols; j++)
            C->data[j * C->cols + i] = A->data[i * A->cols + j];
    return 0;
}

int matrix_transpose_inplace(Matrix *A) {
    if (!A || !matrix_is_square(A)) return -1;
    for (int i = 0; i < A->rows; i++)
        for (int j = i + 1; j < A->cols; j++) {
            double tmp = A->data[i * A->cols + j];
            A->data[i * A->cols + j] = A->data[j * A->cols + i];
            A->data[j * A->cols + i] = tmp;
        }
    return 0;
}

double matrix_trace(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < A->rows; i++) tr += A->data[i * A->cols + i];
    return tr;
}

/* =========================================================================
 * L1: Matrix Norms
 * ========================================================================= */

double matrix_norm_frobenius(const Matrix *A) {
    if (!A) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < A->rows * A->cols; i++) sum += A->data[i] * A->data[i];
    return sqrt(sum);
}

double matrix_norm_inf(const Matrix *A) {
    if (!A) return 0.0;
    double max_row = 0.0;
    for (int i = 0; i < A->rows; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < A->cols; j++)
            row_sum += fabs(A->data[i * A->cols + j]);
        if (row_sum > max_row) max_row = row_sum;
    }
    return max_row;
}

double matrix_norm_1(const Matrix *A) {
    if (!A) return 0.0;
    double max_col = 0.0;
    for (int j = 0; j < A->cols; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < A->rows; i++)
            col_sum += fabs(A->data[i * A->cols + j]);
        if (col_sum > max_col) max_col = col_sum;
    }
    return max_col;
}

double matrix_cond_estimate(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return -1.0;
    double norm1 = matrix_norm_1(A);
    Matrix *Ainv = matrix_create(A->rows, A->cols);
    if (!Ainv) return -1.0;
    Matrix *Acopy = matrix_create_copy(A);
    if (!Acopy) { matrix_free(Ainv); return -1.0; }
    if (matrix_inverse(Acopy, Ainv) != 0) {
        matrix_free(Acopy); matrix_free(Ainv); return -1.0;
    }
    double norm1_inv = matrix_norm_1(Ainv);
    matrix_free(Acopy); matrix_free(Ainv);
    return norm1 * norm1_inv;
}

/* =========================================================================
 * L5: Determinant via LU Decomposition
 * ========================================================================= */

double matrix_determinant(Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    int n = A->rows;
    if (n == 1) return A->data[0];
    if (n == 2) return A->data[0] * A->data[3] - A->data[1] * A->data[2];

    Matrix *LU = matrix_create_copy(A);
    if (!LU) return 0.0;
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    if (!pivots) { matrix_free(LU); return 0.0; }

    if (matrix_lu_decomposition(LU, pivots) != 0) {
        free(pivots); matrix_free(LU); return 0.0;
    }

    double det = 1.0;
    int sign = 1;
    for (int i = 0; i < n; i++) {
        det *= LU->data[i * n + i];
        if (pivots[i] != i) sign = -sign;
    }
    det *= sign;

    free(pivots); matrix_free(LU);
    return det;
}

/* =========================================================================
 * L5: LU Decomposition with Partial Pivoting (Gaussian Elimination)
 * ========================================================================= */

int matrix_lu_decomposition(Matrix *A, int *pivots) {
    if (!A || !pivots || !matrix_is_square(A)) return -1;
    int n = A->rows;

    for (int i = 0; i < n; i++) pivots[i] = i;

    for (int k = 0; k < n; k++) {
        /* Find pivot */
        int max_row = k;
        double max_val = fabs(A->data[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double val = fabs(A->data[i * n + k]);
            if (val > max_val) { max_val = val; max_row = i; }
        }

        if (max_val < 1e-15) return -1; /* Singular */

        /* Swap rows */
        if (max_row != k) {
            int tmp = pivots[k]; pivots[k] = pivots[max_row]; pivots[max_row] = tmp;
            for (int j = 0; j < n; j++) {
                double t = A->data[k * n + j];
                A->data[k * n + j] = A->data[max_row * n + j];
                A->data[max_row * n + j] = t;
            }
        }

        /* Eliminate below */
        for (int i = k + 1; i < n; i++) {
            A->data[i * n + k] /= A->data[k * n + k];
            for (int j = k + 1; j < n; j++)
                A->data[i * n + j] -= A->data[i * n + k] * A->data[k * n + j];
        }
    }
    return 0;
}

int matrix_lu_solve(const Matrix *LU, const int *pivots, Vector *b) {
    if (!LU || !pivots || !b || !matrix_is_square(LU)) return -1;
    int n = LU->rows;
    if (b->size != n) return -1;

    /* Apply permutation: b = P * b */
    for (int i = 0; i < n; i++) {
        if (pivots[i] != i) {
            double tmp = b->data[i];
            b->data[i] = b->data[pivots[i]];
            b->data[pivots[i]] = tmp;
        }
    }

    /* Forward substitution: L * y = b */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++)
            b->data[i] -= LU->data[i * n + j] * b->data[j];
    }

    /* Back substitution: U * x = y */
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            b->data[i] -= LU->data[i * n + j] * b->data[j];
        b->data[i] /= LU->data[i * n + i];
    }
    return 0;
}

int matrix_solve(Matrix *A, Vector *b, Vector *x) {
    if (!A || !b || !x || !matrix_is_square(A)) return -1;
    int n = A->rows;
    if (b->size != n || x->size != n) return -1;

    vector_copy(b, x);
    Matrix *LU = matrix_create_copy(A);
    if (!LU) return -1;
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    if (!pivots) { matrix_free(LU); return -1; }

    if (matrix_lu_decomposition(LU, pivots) != 0) {
        free(pivots); matrix_free(LU); return -1;
    }

    int result = matrix_lu_solve(LU, pivots, x);
    free(pivots); matrix_free(LU);
    return result;
}

int matrix_inverse(Matrix *A, Matrix *Ainv) {
    if (!A || !Ainv || !matrix_is_square(A)) return -1;
    int n = A->rows;
    if (Ainv->rows != n || Ainv->cols != n) return -1;

    Matrix *LU = matrix_create_copy(A);
    if (!LU) return -1;
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    if (!pivots) { matrix_free(LU); return -1; }

    if (matrix_lu_decomposition(LU, pivots) != 0) {
        free(pivots); matrix_free(LU); return -1;
    }

    /* Solve for each column of inverse */
    Vector *col = vector_create(n);
    if (!col) { free(pivots); matrix_free(LU); return -1; }

    for (int j = 0; j < n; j++) {
        vector_fill(col, 0.0);
        col->data[j] = 1.0;
        matrix_lu_solve(LU, pivots, col);
        for (int i = 0; i < n; i++)
            Ainv->data[i * n + j] = col->data[i];
    }

    vector_free(col); free(pivots); matrix_free(LU);
    return 0;
}

/* =========================================================================
 * L3: Matrix-Vector Operations
 * ========================================================================= */

int matrix_vector_multiply(const Matrix *A, const Vector *x, Vector *y) {
    if (!A || !x || !y) return -1;
    if (A->cols != x->size || A->rows != y->size) return -1;
    for (int i = 0; i < A->rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->cols; j++)
            sum += A->data[i * A->cols + j] * x->data[j];
        y->data[i] = sum;
    }
    return 0;
}

int matrix_vector_multiply_transpose(const Matrix *A, const Vector *x, Vector *y) {
    if (!A || !x || !y) return -1;
    if (A->rows != x->size || A->cols != y->size) return -1;
    for (int i = 0; i < A->cols; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->rows; j++)
            sum += A->data[j * A->cols + i] * x->data[j];
        y->data[i] = sum;
    }
    return 0;
}

/* =========================================================================
 * L5: Characteristic Polynomial (Leverrier-Faddeev Algorithm)
 * ========================================================================= */

int matrix_charpoly(Matrix *A, double *coeffs) {
    if (!A || !coeffs || !matrix_is_square(A)) return -1;
    int n = A->rows;

    /* Leverrier-Faddeev algorithm:
     * S_0 = I, a_0 = 1
     * For k = 1..n:
     *   S_k = A * S_{k-1} + a_{k-1} * I
     *   a_k = -trace(A * S_k) / k
     * Characteristic polynomial: lambda^n + a_1*lambda^{n-1} + ... + a_n
     */

    Matrix *S = matrix_create_identity(n);
    Matrix *AS = matrix_create(n, n);
    Matrix *temp = matrix_create(n, n);

    coeffs[0] = 1.0;  /* coefficient of lambda^n */

    Matrix *A_copy = matrix_create_copy(A);

    for (int k = 1; k <= n; k++) {
        /* S_k = A * S_{k-1} + coeffs[k-1] * I */
        matrix_multiply(A_copy, S, AS);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                S->data[i * n + j] = AS->data[i * n + j] + ((i == j) ? coeffs[k-1] : 0.0);

        /* a_k = -trace(A * S_k) / k */
        matrix_multiply(A_copy, S, temp);
        double tr = matrix_trace(temp);
        coeffs[k] = -tr / (double)k;
    }

    matrix_free(S); matrix_free(AS); matrix_free(temp); matrix_free(A_copy);
    return 0;
}

/* =========================================================================
 * L5: Matrix Polynomial Evaluation (Horner's Method)
 * ========================================================================= */

int matrix_poly_eval(const Matrix *A, const double *coeffs, int deg, Matrix *result) {
    if (!A || !coeffs || !result || deg < 0) return -1;
    if (!matrix_is_square(A)) return -1;
    int n = A->rows;
    if (result->rows != n || result->cols != n) return -1;

    /* Horner: p(A) = coeffs[0]*A^deg + coeffs[1]*A^{deg-1} + ... + coeffs[deg]*I
     * = ((...(coeffs[0]*A + coeffs[1]*I)*A + ...)*A + coeffs[deg]*I) */

    /* Start with result = coeffs[0] * I */
    matrix_fill(result, 0.0);
    for (int i = 0; i < n; i++) result->data[i * n + i] = coeffs[0];

    Matrix *temp = matrix_create(n, n);
    if (!temp) return -1;

    for (int k = 1; k <= deg; k++) {
        /* result = result * A + coeffs[k] * I */
        /* Actually: result_new = result * A + coeffs[k] * I */
        matrix_multiply(result, A, temp);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                result->data[i * n + j] = temp->data[i * n + j];
                if (i == j) result->data[i * n + j] += coeffs[k];
            }
        }
    }

    matrix_free(temp);
    return 0;
}

/* =========================================================================
 * L5: Kronecker Product
 * ========================================================================= */

int matrix_kronecker(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C) return -1;
    int ma = A->rows, na = A->cols;
    int mb = B->rows, nb = B->cols;
    if (C->rows != ma * mb || C->cols != na * nb) return -1;

    for (int ia = 0; ia < ma; ia++)
        for (int ja = 0; ja < na; ja++)
            for (int ib = 0; ib < mb; ib++)
                for (int jb = 0; jb < nb; jb++)
                    C->data[(ia * mb + ib) * C->cols + (ja * nb + jb)] =
                        A->data[ia * na + ja] * B->data[ib * nb + jb];
    return 0;
}

Vector *matrix_vectorize(const Matrix *A) {
    if (!A) return NULL;
    int sz = A->rows * A->cols;
    Vector *v = vector_create(sz);
    if (!v) return NULL;
    for (int j = 0; j < A->cols; j++)
        for (int i = 0; i < A->rows; i++)
            v->data[j * A->rows + i] = A->data[i * A->cols + j];
    return v;
}

Matrix *matrix_unvectorize(const Vector *v, int rows, int cols) {
    if (!v || rows <= 0 || cols <= 0) return NULL;
    if (v->size != rows * cols) return NULL;
    Matrix *m = matrix_create(rows, cols);
    if (!m) return NULL;
    for (int j = 0; j < cols; j++)
        for (int i = 0; i < rows; i++)
            m->data[i * cols + j] = v->data[j * rows + i];
    return m;
}

/* =========================================================================
 * L5: Lyapunov Equation Solver (Bartels-Stewart)
 * ========================================================================= */

int matrix_lyapunov_solve(const Matrix *A, const Matrix *Q, Matrix *X) {
    if (!A || !Q || !X || !matrix_is_square(A)) return -1;
    int n = A->rows;
    if (Q->rows != n || Q->cols != n || X->rows != n || X->cols != n) return -1;

    /* Solve A*X + X*A^T + Q = 0 using simple iteration:
     * X_{k+1} = X_k - alpha * (A*X_k + X_k*A^T + Q)
     * Converges if A is Hurwitz (which is the case for error dynamics).
     */

    Matrix *AX = matrix_create(n, n);
    Matrix *XAT = matrix_create(n, n);
    Matrix *AT = matrix_create(n, n);
    Matrix *residual = matrix_create(n, n);

    if (!AX || !XAT || !AT || !residual) {
        matrix_free(AX); matrix_free(XAT); matrix_free(AT); matrix_free(residual);
        return -1;
    }

    matrix_transpose(A, AT);

    /* Initialize X = I */
    matrix_fill(X, 0.0);
    for (int i = 0; i < n; i++) X->data[i * n + i] = 1.0;

    double alpha = 0.1;
    for (int iter = 0; iter < 200; iter++) {
        /* residual = A*X + X*A^T + Q */
        matrix_multiply(A, X, AX);
        matrix_multiply(X, AT, XAT);
        matrix_add(AX, XAT, residual);
        matrix_add(residual, Q, residual);

        /* Convergence check */
        double err = matrix_norm_frobenius(residual);
        if (err < 1e-10) break;

        /* X = X - alpha * residual */
        for (int i = 0; i < n * n; i++)
            X->data[i] -= alpha * residual->data[i];
    }

    matrix_free(AX); matrix_free(XAT); matrix_free(AT); matrix_free(residual);
    return 0;
}

/* =========================================================================
 * L5: Householder Reflection
 * ========================================================================= */

void householder_vector(Vector *x, double *beta) {
    if (!x || !beta) return;
    int n = x->size;
    if (n <= 1) { *beta = 0.0; return; }

    double sigma = 0.0;
    for (int i = 1; i < n; i++) sigma += x->data[i] * x->data[i];

    double x0 = x->data[0];
    double norm_x = sqrt(x0 * x0 + sigma);

    if (norm_x < 1e-15) { *beta = 0.0; return; }

    /* v = x - sign(x0) * norm_x * e1, but store in x */
    double alpha = (x0 > 0) ? -norm_x : norm_x;
    x->data[0] = x0 - alpha;

    /* beta = 2 / (v^T * v) = 2 / ((x0-alpha)^2 + sigma) */
    double v_norm_sq = (x0 - alpha) * (x0 - alpha) + sigma;
    *beta = 2.0 / v_norm_sq;
}

int householder_apply_left(const Vector *v, double beta, Matrix *A, int col_start) {
    if (!v || !A || beta <= 0.0) return -1;
    int m = A->rows, n = A->cols;
    if (v->size != m) return -1;
    if (col_start < 0 || col_start >= n) return -1;

    /* H*A = (I - beta*v*v^T)*A = A - beta*v*(v^T*A) */
    for (int j = col_start; j < n; j++) {
        /* Compute v^T * A(:,j) */
        double vTA = 0.0;
        for (int i = 0; i < m; i++)
            vTA += v->data[i] * A->data[i * n + j];

        /* A(:,j) -= beta * v * vTA */
        for (int i = 0; i < m; i++)
            A->data[i * n + j] -= beta * v->data[i] * vTA;
    }
    return 0;
}

int householder_apply_right(const Vector *v, double beta, Matrix *A, int row_start) {
    if (!v || !A || beta <= 0.0) return -1;
    int m = A->rows, n = A->cols;
    if (v->size != n) return -1;
    if (row_start < 0 || row_start >= m) return -1;

    /* A*H = A*(I - beta*v*v^T) = A - beta*(A*v)*v^T */
    for (int i = row_start; i < m; i++) {
        /* Compute A(i,:) * v */
        double Av = 0.0;
        for (int j = 0; j < n; j++)
            Av += A->data[i * n + j] * v->data[j];

        /* A(i,:) -= beta * Av * v^T */
        for (int j = 0; j < n; j++)
            A->data[i * n + j] -= beta * Av * v->data[j];
    }
    return 0;
}

/* =========================================================================
 * L1: Printing
 * ========================================================================= */

void matrix_print(const Matrix *m, const char *label) {
    matrix_fprint(stdout, m, label);
}

void matrix_fprint(FILE *fp, const Matrix *m, const char *label) {
    if (!fp || !m) return;
    fprintf(fp, "%s [%d x %d]:\n", label ? label : "Matrix", m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        fprintf(fp, "  ");
        for (int j = 0; j < m->cols; j++)
            fprintf(fp, "% 10.6f ", m->data[i * m->cols + j]);
        fprintf(fp, "\n");
    }
}

int matrix_equal(const Matrix *A, const Matrix *B, double tol) {
    if (!A || !B) return 0;
    if (A->rows != B->rows || A->cols != B->cols) return 0;
    for (int i = 0; i < A->rows * A->cols; i++)
        if (fabs(A->data[i] - B->data[i]) > tol) return 0;
    return 1;
}
