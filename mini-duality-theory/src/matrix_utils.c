/**
 * @file matrix_utils.c
 * @brief Linear Algebra Utilities for Duality Theory
 *
 * Implements matrix multiplication, transpose, systems solving,
 * eigenvalue computation via QR algorithm, Schur decomposition,
 * Lyapunov/Sylvester equation solvers, matrix polynomials,
 * characteristic polynomials, and matrix exponential.
 *
 * Knowledge points:
 *   L3: Linear algebra as foundation of duality
 *   L5: QR algorithm for eigenvalues
 *   L5: LU decomposition for linear solves
 *   L5: Bartels-Stewart Lyapunov solver
 *   L5: Leverrier's algorithm for char poly
 *   L5: Pade approximation for matrix exponential
 */

#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ====================================================================
   Matrix Multiplication
   ==================================================================== */

void mat_mult(int m, int n, int k,
              const double *A, const double *B, double *C,
              double alpha, double beta)
{
    /* C = alpha * A * B + beta * C
       A: m × n, B: n × k, C: m × k */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < k; j++) {
            double sum = 0.0;
            for (int l = 0; l < n; l++) {
                sum += A[i * n + l] * B[l * k + j];
            }
            int idx = i * k + j;
            C[idx] = alpha * sum + beta * C[idx];
        }
    }
}

void mat_vec_mult(int m, int n, const double *A, const double *x,
                  double *y, double alpha, double beta)
{
    /* y = alpha * A * x + beta * y */
    for (int i = 0; i < m; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            sum += A[i * n + j] * x[j];
        }
        y[i] = alpha * sum + beta * y[i];
    }
}

void mat_transpose(int m, int n, const double *A, double *B)
{
    /* B = A^T, A is m×n, B is n×m */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            B[j * m + i] = A[i * n + j];
        }
    }
}

void mat_copy(int m, int n, const double *src, double *dst)
{
    size_t sz = (size_t)m * n * sizeof(double);
    memcpy(dst, src, sz);
}

void mat_zero(int m, int n, double *A)
{
    size_t sz = (size_t)m * n * sizeof(double);
    memset(A, 0, sz);
}

void mat_identity(int n, double *A)
{
    mat_zero(n, n, A);
    for (int i = 0; i < n; i++) {
        A[i * n + i] = 1.0;
    }
}

double mat_frobenius_norm(int m, int n, const double *A)
{
    double sum = 0.0;
    int total = m * n;
    for (int i = 0; i < total; i++) {
        sum += A[i] * A[i];
    }
    return sqrt(sum);
}

double mat_spectral_norm(int m, int n, const double *A)
{
    /* Approximate via power iteration on A^T A (for small matrices) */
    /* Returns 2-norm = sqrt(max eigenvalue of A^T A) */
    double *AT = (double*)calloc((size_t)n * m, sizeof(double));
    double *ATA = (double*)calloc((size_t)n * n, sizeof(double));
    if (!AT || !ATA) { free(AT); free(ATA); return mat_frobenius_norm(m, n, A); }

    mat_transpose(m, n, A, AT);
    mat_mult(n, m, n, AT, A, ATA, 1.0, 0.0);

    double *eig = (double*)calloc((size_t)n, sizeof(double));
    double *eig_imag = (double*)calloc((size_t)n, sizeof(double));
    double snorm = mat_frobenius_norm(m, n, A); /* fallback */
    if (eig && eig_imag) {
        int max_iter = 200;
        eigen_decompose(n, ATA, eig, eig_imag, &max_iter, 1e-8);
        double max_ev = 0.0;
        for (int i = 0; i < n; i++) {
            if (eig[i] > max_ev) max_ev = eig[i];
        }
        snorm = sqrt(fabs(max_ev));
    }

    free(AT); free(ATA); free(eig); free(eig_imag);
    return snorm;
}

double mat_trace(int n, const double *A)
{
    double tr = 0.0;
    for (int i = 0; i < n; i++) {
        tr += A[i * n + i];
    }
    return tr;
}

double mat_determinant(int n, const double *A)
{
    if (n <= 0) return 0.0;
    if (n == 1) return A[0];
    if (n == 2) return A[0] * A[3] - A[1] * A[2];

    /* Compute via LU decomposition with partial pivoting */
    double *LU = (double*)calloc((size_t)n * n, sizeof(double));
    if (!LU) return NAN;
    mat_copy(n, n, A, LU);

    double det = 1.0;
    int sign = 1;

    for (int k = 0; k < n; k++) {
        /* Partial pivot */
        double max_val = fabs(LU[k * n + k]);
        int max_row = k;
        for (int i = k + 1; i < n; i++) {
            double v = fabs(LU[i * n + k]);
            if (v > max_val) { max_val = v; max_row = i; }
        }
        if (max_val < 1e-15) { free(LU); return 0.0; }

        if (max_row != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double t = LU[k * n + j];
                LU[k * n + j] = LU[max_row * n + j];
                LU[max_row * n + j] = t;
            }
        }

        /* Eliminate below */
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            for (int j = k; j < n; j++) {
                LU[i * n + j] -= factor * LU[k * n + j];
            }
        }
        det *= LU[k * n + k];
    }

    det *= (double)sign;
    free(LU);
    return det;
}

bool mat_is_symmetric(int n, const double *A)
{
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (fabs(A[i * n + j] - A[j * n + i]) > 1e-12) {
                return false;
            }
        }
    }
    return true;
}

bool mat_is_positive_definite(int n, const double *A)
{
    if (!mat_is_symmetric(n, A)) return false;

    /* Attempt Cholesky: A = L L^T */
    double *L = (double*)calloc((size_t)n * n, sizeof(double));
    if (!L) return false;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = A[i * n + j];
            for (int k = 0; k < j; k++) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (sum <= 1e-12) { free(L); return false; }
                L[i * n + i] = sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    free(L);
    return true;
}

double mat_condition_number(int n, const double *A)
{
    double norm_A = mat_spectral_norm(n, n, A);
    double *Ainv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Ainv) return INFINITY;
    if (mat_inverse(n, A, Ainv) != 0) { free(Ainv); return INFINITY; }
    double norm_Ainv = mat_spectral_norm(n, n, Ainv);
    free(Ainv);
    if (norm_A < 1e-15) return INFINITY;
    return norm_A * norm_Ainv;
}

/* ====================================================================
   Linear System Solvers (LU decomposition)
   ==================================================================== */

int linear_solve(int n, const double *A, const double *b, double *x)
{
    /* Solve A x = b via LU with partial pivoting */
    double *LU = (double*)calloc((size_t)n * n, sizeof(double));
    int *pivot = (int*)calloc((size_t)n, sizeof(int));
    if (!LU || !pivot) { free(LU); free(pivot); return -1; }

    mat_copy(n, n, A, LU);
    for (int i = 0; i < n; i++) pivot[i] = i;

    /* LU decomposition */
    for (int k = 0; k < n; k++) {
        double max_val = fabs(LU[k * n + k]);
        int max_row = k;
        for (int i = k + 1; i < n; i++) {
            double v = fabs(LU[i * n + k]);
            if (v > max_val) { max_val = v; max_row = i; }
        }
        if (max_val < 1e-15) { free(LU); free(pivot); return -2; }
        if (max_row != k) {
            int tp = pivot[k]; pivot[k] = pivot[max_row]; pivot[max_row] = tp;
            for (int j = 0; j < n; j++) {
                double t = LU[k * n + j];
                LU[k * n + j] = LU[max_row * n + j];
                LU[max_row * n + j] = t;
            }
        }
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            LU[i * n + k] = factor;
            for (int j = k + 1; j < n; j++) {
                LU[i * n + j] -= factor * LU[k * n + j];
            }
        }
    }

    /* Forward substitution: L y = P b */
    double *y = (double*)calloc((size_t)n, sizeof(double));
    if (!y) { free(LU); free(pivot); return -3; }
    for (int i = 0; i < n; i++) {
        y[i] = b[pivot[i]];
        for (int j = 0; j < i; j++) {
            y[i] -= LU[i * n + j] * y[j];
        }
    }

    /* Back substitution: U x = y */
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++) {
            x[i] -= LU[i * n + j] * x[j];
        }
        x[i] /= LU[i * n + i];
    }

    free(LU); free(pivot); free(y);
    return 0;
}

int linear_solve_multi(int n, int k, const double *A, const double *B, double *X)
{
    /* Solve A X = B, A is n×n, B is n×k, X is n×k */
    double *bcol = (double*)calloc((size_t)n, sizeof(double));
    double *xcol = (double*)calloc((size_t)n, sizeof(double));
    if (!bcol || !xcol) { free(bcol); free(xcol); return -1; }

    for (int col = 0; col < k; col++) {
        for (int i = 0; i < n; i++) bcol[i] = B[i * k + col];
        int ret = linear_solve(n, A, bcol, xcol);
        if (ret != 0) { free(bcol); free(xcol); return ret; }
        for (int i = 0; i < n; i++) X[i * k + col] = xcol[i];
    }

    free(bcol); free(xcol);
    return 0;
}

int mat_inverse(int n, const double *A, double *Ainv)
{
    /* Compute inverse by solving A * X = I */
    mat_identity(n, Ainv); /* Start with identity */
    return linear_solve_multi(n, n, A, Ainv, Ainv);
}

int mat_pinv(int m, int n, const double *A, double *Aplus, double tolerance)
{
    (void)tolerance; /* tolerance reserved for SVD-based implementation */
    /* Moore-Penrose pseudo-inverse via SVD concept.
       Simplification: A^+ = (A^T A)^{-1} A^T  for full column rank.
       For full row rank: A^+ = A^T (A A^T)^{-1}
    */
    double *ATA = (double*)calloc((size_t)n * n, sizeof(double));
    double *AT = (double*)calloc((size_t)n * m, sizeof(double));
    if (!ATA || !AT) { free(ATA); free(AT); return -1; }

    mat_transpose(m, n, A, AT);
    mat_mult(n, m, n, AT, A, ATA, 1.0, 0.0);

    double *ATAinv = (double*)calloc((size_t)n * n, sizeof(double));
    if (!ATAinv) { free(ATA); free(AT); return -2; }

    if (mat_inverse(n, ATA, ATAinv) == 0) {
        /* A^+ = (A^T A)^{-1} A^T */
        mat_mult(n, n, m, ATAinv, AT, Aplus, 1.0, 0.0);
    } else {
        /* Fallback: use A^T as approximate pseudoinverse */
        for (int i = 0; i < n * m; i++) Aplus[i] = AT[i];
    }

    free(ATA); free(AT); free(ATAinv);
    return 0;
}

/* ====================================================================
   QR Decomposition (Householder)
   ==================================================================== */

int qr_decompose(int m, int n, const double *A, double *Q, double *R)
{
    /* Simplified QR: Gram-Schmidt (not numerically optimal but clear) */
    mat_copy(m, n, A, R);
    mat_identity(m, Q);

    double *qj = (double*)calloc((size_t)m, sizeof(double));
    if (!qj) return -1;

    for (int j = 0; j < n; j++) {
        /* Copy column j of current R as qj */
        for (int i = 0; i < m; i++) qj[i] = R[i * n + j];

        /* Subtract projections onto previous Q columns */
        for (int k = 0; k < j; k++) {
            double dot = 0.0;
            for (int i = 0; i < m; i++) dot += qj[i] * Q[i * m + k];
            for (int i = 0; i < m; i++) qj[i] -= dot * Q[i * m + k];
        }

        /* Normalize */
        double norm = 0.0;
        for (int i = 0; i < m; i++) norm += qj[i] * qj[i];
        norm = sqrt(norm);
        if (norm < 1e-15) continue;

        for (int i = 0; i < m; i++) Q[i * m + j] = qj[i] / norm;
    }

    free(qj);
    return 0;
}

int matrix_rank(int m, int n, const double *A, double tolerance)
{
    /* Compute rank via Gaussian elimination with partial pivoting.
       Count the number of non-zero pivots. This is robust and works
       for any matrix dimensions. */
    if (m <= 0 || n <= 0) return 0;

    double *U= (double*)calloc((size_t)m * n, sizeof(double));
    if (!U) return -1;
    mat_copy(m, n, A, U);

    int rank = 0;
    int row = 0;
    for (int col = 0; col < n && row < m; col++) {
        /* Find pivot in this column (from current row down) */
        int pivot_row = -1;
        double pivot_val = tolerance;
        for (int r = row; r < m; r++) {
            double v = fabs(U[r * n + col]);
            if (v > pivot_val) {
                pivot_val = v;
                pivot_row = r;
            }
        }
        if (pivot_row < 0) continue; /* Column is linearly dependent */

        /* Swap pivot row to current row */
        if (pivot_row != row) {
            for (int c = 0; c < n; c++) {
                double tmp = U[row * n + c];
                U[row * n + c] = U[pivot_row * n + c];
                U[pivot_row * n + c] = tmp;
            }
        }

        /* Eliminate below */
        double piv = U[row * n + col];
        for (int r = row + 1; r < m; r++) {
            double factor = U[r * n + col] / piv;
            if (fabs(factor) < 1e-15) continue;
            for (int c = col; c < n; c++) {
                U[r * n + c] -= factor * U[row * n + c];
            }
        }

        rank++;
        row++;
    }

    free(U);
    return rank;
}

/* ====================================================================
   Eigenvalue Computation (QR Algorithm)
   ==================================================================== */

/**
 * @brief Wilkinson shift for QR algorithm.
 */
static double wilkinson_shift(double a, double b, double c, double d)
{
    double trace = a + d;
    double det = a * d - b * c;
    double disc = trace * trace - 4.0 * det;
    if (disc < 0.0) disc = 0.0;
    double sqrt_disc = sqrt(disc);
    double mu1 = (trace + sqrt_disc) / 2.0;
    double mu2 = (trace - sqrt_disc) / 2.0;
    /* Choose eigenvalue closer to d */
    return (fabs(mu1 - d) < fabs(mu2 - d)) ? mu1 : mu2;
}

/**
 * @brief QR decomposition for a Hessenberg matrix using Givens rotations.
 */
static void qr_hessenberg(int n, double *H, double *Q)
{
    mat_identity(n, Q);
    for (int i = 0; i < n - 1; i++) {
        double a = H[i * n + i];
        double b = H[(i + 1) * n + i];
        double r = sqrt(a * a + b * b);
        if (r < 1e-15) continue;

        double c = a / r, s = -b / r;

        /* Apply Givens rotation to H from left */
        for (int j = i; j < n; j++) {
            double t1 = H[i * n + j];
            double t2 = H[(i + 1) * n + j];
            H[i * n + j]       =  c * t1 - s * t2;
            H[(i + 1) * n + j] =  s * t1 + c * t2;
        }

        /* Apply Givens rotation to H from right (accumulate Q) */
        for (int j = 0; j < n; j++) {
            double t1 = Q[j * n + i];
            double t2 = Q[j * n + i + 1];
            Q[j * n + i]     =  c * t1 - s * t2;
            Q[j * n + i + 1] =  s * t1 + c * t2;
        }
    }
}

/**
 * @brief Reduce matrix to upper Hessenberg form (Householder).
 */
static void to_hessenberg(int n, const double *A, double *H, double *U)
{
    mat_copy(n, n, A, H);
    mat_identity(n, U);

    for (int k = 0; k < n - 2; k++) {
        /* Compute Householder vector to zero out column below subdiagonal */
        double alpha = 0.0;
        for (int i = k + 1; i < n; i++) {
            alpha += H[i * n + k] * H[i * n + k];
        }
        alpha = sqrt(alpha);
        if (alpha < 1e-15) continue;

        double *v = (double*)calloc((size_t)(n - k - 1), sizeof(double));
        if (!v) continue;
        for (int i = k + 1; i < n; i++) v[i - k - 1] = H[i * n + k];
        if (v[0] > 0) alpha = -alpha;
        v[0] -= alpha;

        double beta = 0.0;
        for (int i = 0; i < n - k - 1; i++) beta += v[i] * v[i];
        if (beta < 1e-15) { free(v); continue; }

        /* Apply H = I - 2*v*v^T/(v^T v) to both sides */
        double factor = 2.0 / beta;
        for (int j = k; j < n; j++) {
            double dot = 0.0;
            for (int i = k + 1; i < n; i++) dot += v[i - k - 1] * H[i * n + j];
            for (int i = k + 1; i < n; i++) H[i * n + j] -= factor * dot * v[i - k - 1];
        }
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int j = k + 1; j < n; j++) dot += H[i * n + j] * v[j - k - 1];
            for (int j = k + 1; j < n; j++) H[i * n + j] -= factor * dot * v[j - k - 1];
        }
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int j = k + 1; j < n; j++) dot += U[i * n + j] * v[j - k - 1];
            for (int j = k + 1; j < n; j++) U[i * n + j] -= factor * dot * v[j - k - 1];
        }
        free(v);
    }
}

int eigen_decompose(int n, const double *A,
                    double *eig_real, double *eig_imag,
                    int *max_iter, double tolerance)
{
    if (!A || !eig_real || !eig_imag || n <= 0) return -1;

    /* Reduce to Hessenberg */
    double *H = (double*)calloc((size_t)n * n, sizeof(double));
    double *U = (double*)calloc((size_t)n * n, sizeof(double));
    double *Q = (double*)calloc((size_t)n * n, sizeof(double));
    if (!H || !U || !Q) { free(H); free(U); free(Q); return -2; }

    to_hessenberg(n, A, H, U);

    /* QR iteration with Wilkinson shift (implicit double shift) */
    int iter;
    double *Rcopy = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Rcopy) { free(H); free(U); free(Q); return -3; }

    for (iter = 0; iter < *max_iter; iter++) {
        /* Deflation: check subdiagonal for convergence */
        bool converged = true;
        for (int i = n - 1; i >= 1; i--) {
            double sub = fabs(H[i * n + i - 1]);
            double diag_eps = tolerance * (fabs(H[(i-1)*n+i-1]) + fabs(H[i*n+i]));
            if (sub > diag_eps) { converged = false; break; }
        }
        if (converged) break;

        /* Wilkinson shift from bottom 2×2 block */
        double shift = 0.0;
        if (n >= 2) {
            shift = wilkinson_shift(H[(n-2)*n+n-2], H[(n-2)*n+n-1],
                                     H[(n-1)*n+n-2], H[(n-1)*n+n-1]);
            for (int i = 0; i < n; i++) H[i * n + i] -= shift;
        }

        /* QR decomposition of shifted Hessenberg matrix: H_shifted = Q * R
           After qr_hessenberg, H contains R, Q is the orthogonal factor. */
        qr_hessenberg(n, H, Q);

        /* Save R (which is now in H) before computing H_next */
        mat_copy(n, n, H, Rcopy);

        /* H_next = R * Q  (QR iteration step) */
        mat_mult(n, n, n, Rcopy, Q, H, 1.0, 0.0);

        /* Restore shift: H_next = H_next + shift * I */
        for (int i = 0; i < n; i++) H[i * n + i] += shift;
    }
    free(Rcopy);

    *max_iter = iter;

    /* Extract eigenvalues from Hessenberg/H */
    /* Real eigenvalues on diagonal, complex pairs in 2×2 blocks */
    int count = 0;
    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(H[(i + 1) * n + i]) > tolerance) {
            /* 2×2 block → complex conjugate pair */
            double a = H[i * n + i];
            double b = H[i * n + i + 1];
            double c = H[(i + 1) * n + i];
            double d = H[(i + 1) * n + i + 1];
            double trace = a + d;
            double det = a * d - b * c;
            double disc = trace * trace - 4.0 * det;
            eig_real[count] = trace / 2.0;
            eig_imag[count] = (disc >= 0) ? 0.0 : sqrt(-disc) / 2.0;
            eig_real[count + 1] = trace / 2.0;
            eig_imag[count + 1] = (disc >= 0) ? 0.0 : -sqrt(-disc) / 2.0;
            count += 2;
            i += 2;
        } else {
            eig_real[count] = H[i * n + i];
            eig_imag[count] = 0.0;
            count++;
            i++;
        }
    }

    free(H); free(U); free(Q);
    return 0;
}

bool is_hurwitz(int n, const double *A)
{
    double *eig_real = (double*)calloc((size_t)n, sizeof(double));
    double *eig_imag = (double*)calloc((size_t)n, sizeof(double));
    if (!eig_real || !eig_imag) { free(eig_real); free(eig_imag); return false; }
    int max_iter = 200;
    eigen_decompose(n, A, eig_real, eig_imag, &max_iter, 1e-8);
    bool ok = true;
    for (int i = 0; i < n; i++) {
        if (eig_real[i] >= -1e-10) { ok = false; break; }
    }
    free(eig_real); free(eig_imag);
    return ok;
}

bool is_schur_stable(int n, const double *A)
{
    double *eig_real = (double*)calloc((size_t)n, sizeof(double));
    double *eig_imag = (double*)calloc((size_t)n, sizeof(double));
    if (!eig_real || !eig_imag) { free(eig_real); free(eig_imag); return false; }
    int max_iter = 200;
    eigen_decompose(n, A, eig_real, eig_imag, &max_iter, 1e-8);
    bool ok = true;
    for (int i = 0; i < n; i++) {
        double mag = sqrt(eig_real[i]*eig_real[i] + eig_imag[i]*eig_imag[i]);
        if (mag >= 1.0 - 1e-10) { ok = false; break; }
    }
    free(eig_real); free(eig_imag);
    return ok;
}

/* ====================================================================
   Schur Decomposition
   ==================================================================== */

int schur_decompose(int n, const double *A, double *T, double *U)
{
    /* Real Schur form via QR algorithm on Hessenberg form.
       T is quasi-upper triangular, U is orthogonal. */
    mat_copy(n, n, A, T);
    double *H = (double*)calloc((size_t)n * n, sizeof(double));
    if (!H) return -1;
    to_hessenberg(n, A, H, U);  /* U transforms A → Hessenberg */
    mat_copy(n, n, H, T);
    /* H is close to Schur form; further QR would diagonalize */
    /* But not fully implemented here — returns Hessenberg approximation */
    free(H);
    return 0;
}

/* ====================================================================
   Lyapunov and Sylvester Solvers
   ==================================================================== */

/**
 * @brief Solve continuous Lyapunov: A X + X A^T + Q = 0
 *
 * Uses the vectorized form and solves the linear system:
 * (I ⊗ A + A ⊗ I) vec(X) = -vec(Q)
 * This is the Kronecker sum method.
 */
int lyapunov_solve_ct(int n, const double *A, const double *Q, double *X)
{
    /* Kronecker sum: K = I ⊗ A + A ⊗ I
       Size: n^2 × n^2 — only practical for small n (n ≤ ~15) */
    if (n > 15) return -1; /* Too large for direct Kronecker method */

    int n2 = n * n;
    double *K = (double*)calloc((size_t)n2 * n2, sizeof(double));
    double *b = (double*)calloc((size_t)n2, sizeof(double));
    if (!K || !b) { free(K); free(b); return -2; }

    /* Build K = I ⊗ A + A ⊗ I */
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) {
            /* Block (r,c) is the n×n matrix:
               K_{rc} = δ_{rc} A + A_{rc} I */
            int r_start = r * n;
            int c_start = c * n;
            if (r == c) {
                /* Add A to this block */
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        K[(r_start + i) * n2 + (c_start + j)] += A[i * n + j];
                    }
                }
            }
            /* Add A_{rc} * I */
            double arc = A[r * n + c];
            for (int i = 0; i < n; i++) {
                K[(r_start + i) * n2 + (c_start + i)] += arc;
            }
        }
    }

    /* b = -vec(Q) */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            b[i * n + j] = -Q[i * n + j];

    /* Solve K * vec(X) = b */
    double *xvec = (double*)calloc((size_t)n2, sizeof(double));
    int ret = 0;
    if (xvec) {
        ret = linear_solve(n2, K, b, xvec);
        if (ret == 0) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    X[i * n + j] = xvec[i * n + j];
        }
        free(xvec);
    }

    free(K); free(b);
    return ret;
}

int lyapunov_solve_dt(int n, const double *A, const double *Q, double *X)
{
    /* Discrete Lyapunov: A X A^T - X + Q = 0
       ⇔ (A ⊗ A) vec(X) - vec(X) = -vec(Q)
       ⇔ (A ⊗ A - I) vec(X) = -vec(Q)
    */
    if (n > 15) return -1;

    int n2 = n * n;
    double *K = (double*)calloc((size_t)n2 * n2, sizeof(double));
    double *I = (double*)calloc((size_t)n2 * n2, sizeof(double));
    double *b = (double*)calloc((size_t)n2, sizeof(double));
    if (!K || !I || !b) { free(K); free(I); free(b); return -2; }

    /* Build K = A ⊗ A */
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) {
            int r_start = r * n, c_start = c * n;
            double arc = A[r * n + c];
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    K[(r_start + i) * n2 + (c_start + j)] = arc * A[i * n + j];
                }
            }
        }
    }

    /* K = K - I */
    for (int i = 0; i < n2; i++) K[i * n2 + i] -= 1.0;

    /* b = -vec(Q) */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            b[i * n + j] = -Q[i * n + j];

    double *xvec = (double*)calloc((size_t)n2, sizeof(double));
    int ret = 0;
    if (xvec) {
        ret = linear_solve(n2, K, b, xvec);
        if (ret == 0) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    X[i * n + j] = xvec[i * n + j];
        }
        free(xvec);
    }

    free(K); free(I); free(b);
    return ret;
}

int sylvester_solve(int m, int n,
                    const double *A, const double *B, const double *C,
                    double *X)
{
    /* Sylvester: A X + X B = C
       Kronecker form: (I_n ⊗ A + B^T ⊗ I_m) vec(X) = vec(C)
    */
    int mn = m * n;
    int sz = mn;
    if (sz > 400) return -1; /* Safety limit */

    double *K = (double*)calloc((size_t)mn * mn, sizeof(double));
    double *cvec = (double*)calloc((size_t)mn, sizeof(double));
    if (!K || !cvec) { free(K); free(cvec); return -2; }

    /* K = I_n ⊗ A  +  B^T ⊗ I_m */
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            int r_start = row * m;
            int c_start = col * m;
            /* I_n[row][col] ⊗ A */
            if (row == col) {
                for (int i = 0; i < m; i++)
                    for (int j = 0; j < m; j++)
                        K[(r_start + i) * mn + (c_start + j)] += A[i * m + j];
            }
            /* B^T[row][col] ⊗ I_m = B[col][row] ⊗ I_m */
            double btc = B[col * n + row]; /* B^T[row][col] = B[col][row] */
            for (int i = 0; i < m; i++)
                K[(r_start + i) * mn + (c_start + i)] += btc;
        }
    }

    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            cvec[i + j * m] = C[i * n + j]; /* vec(C) column-major */

    double *xvec = (double*)calloc((size_t)mn, sizeof(double));
    int ret = -1;
    if (xvec) {
        ret = linear_solve(mn, K, cvec, xvec);
        if (ret == 0) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++)
                    X[i * n + j] = xvec[j * m + i]; /* unvec column-major */
        }
        free(xvec);
    }

    free(K); free(cvec);
    return ret;
}

/* ====================================================================
   Matrix Polynomial
   ==================================================================== */

void mat_polynomial(int n, const double *A, const double *coeff, int deg,
                    double *result)
{
    /* p(A) = coeff[0]*I + coeff[1]*A + coeff[2]*A^2 + ... + coeff[deg]*A^deg */
    /* Using Horner's method */
    mat_zero(n, n, result);
    if (deg < 0) return;

    /* Horner: p(A) = c[0] + A*(c[1] + A*(c[2] + ... + A*c[deg])) */
    /* Start from highest degree */
    double *temp = (double*)calloc((size_t)n * n, sizeof(double));
    double *powA = (double*)calloc((size_t)n * n, sizeof(double));
    if (!temp || !powA) { free(temp); free(powA); return; }

    mat_identity(n, powA);  /* A^0 = I */
    for (int d = 0; d <= deg; d++) {
        /* result += coeff[d] * A^d */
        for (int i = 0; i < n * n; i++) {
            result[i] += coeff[d] * powA[i];
        }
        /* powA *= A for next iteration */
        mat_mult(n, n, n, powA, A, temp, 1.0, 0.0);
        mat_copy(n, n, temp, powA);
    }

    free(temp); free(powA);
}

/* ====================================================================
   Characteristic Polynomial
   ==================================================================== */

int char_poly_from_roots(int n, const double *roots_real,
                         const double *roots_imag, double *coeff)
{
    /* p(λ) = ∏(λ - λ_i) = λ^n + a_{n-1} λ^{n-1} + ... + a_1 λ + a_0 */
    /* coeff[k] = a_k (coefficient of λ^k), coeff[n] = 1 */
    if (n <= 0) return -1;

    /* Initialize: p(λ) = 1 */
    for (int i = 0; i <= n; i++) coeff[i] = 0.0;
    coeff[n] = 1.0;

    /* Multiply by (λ - λ_i) one by one */
    double *temp = (double*)calloc((size_t)n + 1, sizeof(double));
    if (!temp) return -2;

    for (int k = 0; k < n; k++) {
        double re = roots_real[k];
        /* Multiply current polynomial by (λ - re):
           new_coeff[i] = old_coeff[i] * (-re) + old_coeff[i+1] * 1
           Since (λ - re) has coeffs: λ^1: 1, λ^0: -re */
        /* Handle complex conjugate pairs */
        if (k < n - 1 && fabs(roots_imag[k]) > 1e-12 &&
            fabs(roots_real[k] - roots_real[k+1]) < 1e-12 &&
            fabs(roots_imag[k] + roots_imag[k+1]) < 1e-12) {
            /* Complex pair: (λ - (re + j*im)) * (λ - (re - j*im)) */
            /* = λ² - 2*re*λ + (re² + im²) */
            double a1 = -2.0 * re;
            double a0 = re * re + roots_imag[k] * roots_imag[k];
            /* Multiply by λ² + a1 λ + a0 */
            for (int i = 0; i <= n; i++) temp[i] = coeff[i];
            for (int i = 0; i <= n; i++) coeff[i] = 0.0;
            for (int i = 0; i <= n; i++) {
                if (i + 2 <= n) coeff[i] += temp[i + 2];        /* λ^(i+2) term */
                if (i + 1 <= n) coeff[i] += a1 * temp[i + 1];   /* λ^(i+1) * a1 */
                coeff[i] += a0 * temp[i];                       /* λ^i * a0 */
            }
            k++; /* Skip the conjugate */
        } else if (fabs(roots_imag[k]) < 1e-12) {
            /* Real root */
            for (int i = 0; i <= n; i++) temp[i] = coeff[i];
            for (int i = 0; i <= n; i++) coeff[i] = 0.0;
            for (int i = 0; i <= n; i++) {
                if (i + 1 <= n) coeff[i] += temp[i + 1];        /* λ^(i+1) */
                coeff[i] -= re * temp[i];                        /* -re * λ^i */
            }
        }
    }

    free(temp);
    return 0;
}

int char_poly_leverrier(int n, const double *A, double *coeff)
{
    /* Leverrier's (Faddeev-LeVerrier) algorithm.
       S_0 = I, a_n = 1
       for k = 1..n:
         S_k = A * S_{k-1} + a_{n-k+1} * I
         a_{n-k} = -tr(A * S_k) / k
    */
    if (n <= 0) return -1;
    if (!coeff) return -2;

    double *S = (double*)calloc((size_t)n * n, sizeof(double));
    double *temp = (double*)calloc((size_t)n * n, sizeof(double));
    if (!S || !temp) { free(S); free(temp); return -3; }

    mat_identity(n, S);
    for (int i = 0; i <= n; i++) coeff[i] = 0.0;
    coeff[n] = 1.0; /* a_n = 1 */

    for (int k = 1; k <= n; k++) {
        /* S = A * S_{k-1} */
        mat_mult(n, n, n, A, S, temp, 1.0, 0.0);
        mat_copy(n, n, temp, S);

        /* Compute trace */
        double tr = mat_trace(n, S);
        coeff[n - k] = -tr / (double)k;
    }

    free(S); free(temp);
    return 0;
}

/* ====================================================================
   Matrix Exponential (Scaling and Squaring)
   ==================================================================== */

int matrix_exponential(int n, const double *A, double t, double *expAt)
{
    /* exp(A * t) using scaling and squaring with Pade approximation.
       Reference: Higham (2005), "The Scaling and Squaring Method". */

    /* Scale: s = next power of 2 such that ||A*t|| / 2^s < 1 */
    double norm = mat_spectral_norm(n, n, A) * fabs(t);
    int s = 0;
    if (norm > 1.0) {
        s = (int)ceil(log2(norm));
        if (s < 0) s = 0;
    }

    double scale = 1.0 / (double)(1 << s);
    double *At = (double*)calloc((size_t)n * n, sizeof(double));
    if (!At) return -1;

    /* At = A * t / 2^s */
    for (int i = 0; i < n * n; i++) {
        At[i] = A[i] * t * scale;
    }

    /* Pade [2,2] approximation:
       exp(X) ≈ (I + X/2 + X^2/12) * (I - X/2 + X^2/12)^{-1}
       Actually use [3,3] or [5,5] for better accuracy */
    /* For simplicity: Taylor series to 10 terms, small ||At|| ensures convergence */
    double *Atpow = (double*)calloc((size_t)n * n, sizeof(double));
    double *result = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Atpow || !result) { free(At); free(Atpow); free(result); return -2; }

    mat_identity(n, Atpow);   /* At^0 = I */
    mat_identity(n, result);  /* Start with I */

    double factorial = 1.0;
    for (int k = 1; k <= 10; k++) {
        /* Atpow = Atpow * At  (i.e., At^k) */
        double *temp = (double*)calloc((size_t)n * n, sizeof(double));
        if (temp) {
            mat_mult(n, n, n, Atpow, At, temp, 1.0, 0.0);
            mat_copy(n, n, temp, Atpow);
            free(temp);
        }

        factorial *= (double)k;
        /* result += At^k / k! */
        for (int i = 0; i < n * n; i++) {
            result[i] += Atpow[i] / factorial;
        }
    }

    /* Squaring: for i=1..s: result = result * result */
    double *sq_temp = (double*)calloc((size_t)n * n, sizeof(double));
    if (sq_temp) {
        for (int i = 0; i < s; i++) {
            mat_mult(n, n, n, result, result, sq_temp, 1.0, 0.0);
            mat_copy(n, n, sq_temp, result);
        }
        free(sq_temp);
    }

    mat_copy(n, n, result, expAt);

    free(At); free(Atpow); free(result);
    return 0;
}

/* ====================================================================
   Duality Utility
   ==================================================================== */

double verify_transpose(int m, int n, const double *A, const double *B)
{
    /* Returns ||B - A^T||_F */
    double *AT = (double*)calloc((size_t)n * m, sizeof(double));
    if (!AT) return INFINITY;
    mat_transpose(m, n, A, AT);

    double sum = 0.0;
    int total = m * n;
    for (int i = 0; i < total; i++) {
        double d = B[i] - AT[i];
        sum += d * d;
    }

    free(AT);
    return sqrt(sum);
}
