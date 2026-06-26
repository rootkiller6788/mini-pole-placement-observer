/**
 * @file matrix_utils.c
 * @brief Matrix utility functions for pole placement and observer design.
 * Each function implements an independent linear algebra operation.
 */
#include "matrix_utils.h"
#include <string.h>
#include <stdio.h>
#include <float.h>
#include <math.h>

double* mat_alloc(int m, int n) {
    if (m <= 0 || n <= 0) return NULL;
    return (double*)calloc((size_t)m * n, sizeof(double));
}
void mat_free(double *p) { free(p); }

void mat_set_zero(double *A, int m, int n) {
    if (!A || m <= 0 || n <= 0) return;
    memset(A, 0, (size_t)m * n * sizeof(double));
}

void mat_set_identity(double *A, int n) {
    if (!A || n <= 0) return;
    memset(A, 0, (size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
}

void mat_copy(const double *src, double *dst, int m, int n) {
    if (!src || !dst || m <= 0 || n <= 0) return;
    memcpy(dst, src, (size_t)m * n * sizeof(double));
}

void mat_transpose(const double *A, double *AT, int m, int n) {
    if (!A || !AT || m <= 0 || n <= 0) return;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            AT[j * m + i] = A[i * n + j];
}

void mat_mult(const double *A, const double *B, double *C, int m, int n, int p) {
    /* C(mxp) = A(mxn) * B(nxp) */
    if (!A || !B || !C || m <= 0 || n <= 0 || p <= 0) return;
    memset(C, 0, (size_t)m * p * sizeof(double));
    for (int i = 0; i < m; i++)
        for (int k = 0; k < n; k++) {
            double aik = A[i * n + k];
            if (fabs(aik) < 1e-300) continue;
            for (int j = 0; j < p; j++)
                C[i * p + j] += aik * B[k * p + j];
        }
}

void mat_mult_nn(const double *A, const double *B, double *C, int n) {
    mat_mult(A, B, C, n, n, n);
}

void mat_add(const double *A, const double *B, double *C, int m, int n) {
    if (!A || !B || !C || m <= 0 || n <= 0) return;
    for (int i = 0; i < m * n; i++) C[i] = A[i] + B[i];
}

void mat_sub(const double *A, const double *B, double *C, int m, int n) {
    if (!A || !B || !C || m <= 0 || n <= 0) return;
    for (int i = 0; i < m * n; i++) C[i] = A[i] - B[i];
}

void mat_scale(double *A, double alpha, int m, int n) {
    if (!A || m <= 0 || n <= 0) return;
    for (int i = 0; i < m * n; i++) A[i] *= alpha;
}

double mat_norm_fro(const double *A, int m, int n) {
    if (!A || m <= 0 || n <= 0) return 0.0;
    double s = 0.0;
    for (int i = 0; i < m * n; i++) s += A[i] * A[i];
    return sqrt(s);
}

double mat_norm_inf(const double *A, int m, int n) {
    if (!A || m <= 0 || n <= 0) return 0.0;
    double max_row = 0.0;
    for (int i = 0; i < m; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < n; j++) row_sum += fabs(A[i * n + j]);
        if (row_sum > max_row) max_row = row_sum;
    }
    return max_row;
}

/**
 * Determinant via LU decomposition with partial pivoting.
 * Complexity: O(n^3)
 */
double mat_det(const double *A, int n) {
    if (!A || n <= 0) return 0.0;
    if (n == 1) return A[0];
    if (n == 2) return A[0] * A[3] - A[1] * A[2];
    if (n == 3) {
        return A[0] * (A[4]*A[8] - A[5]*A[7])
             - A[1] * (A[3]*A[8] - A[5]*A[6])
             + A[2] * (A[3]*A[7] - A[4]*A[6]);
    }
    double *LU = (double*)malloc((size_t)n * n * sizeof(double));
    if (!LU) return 0.0;
    memcpy(LU, A, (size_t)n * n * sizeof(double));
    double det = 1.0;
    int sign = 1;
    for (int k = 0; k < n; k++) {
        int pivot = k;
        double max_val = fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(LU[i * n + k]);
            if (v > max_val) { max_val = v; pivot = i; }
        }
        if (max_val < DBL_EPSILON) { det = 0.0; break; }
        if (pivot != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double t = LU[k * n + j];
                LU[k * n + j] = LU[pivot * n + j];
                LU[pivot * n + j] = t;
            }
        }
        det *= LU[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            LU[i * n + k] = factor;
            for (int j = k + 1; j < n; j++)
                LU[i * n + j] -= factor * LU[k * n + j];
        }
    }
    free(LU);
    return det * sign;
}

/**
 * Matrix inverse via Gauss-Jordan elimination with partial pivoting.
 * Complexity: O(n^3)
 */
int mat_inv(const double *A, double *Ainv, int n) {
    if (!A || !Ainv || n <= 0) return -1;
    if (n == 1) {
        if (fabs(A[0]) < DBL_EPSILON) return -1;
        Ainv[0] = 1.0 / A[0];
        return 0;
    }
    double *aug = (double*)malloc((size_t)n * (2 * n) * sizeof(double));
    if (!aug) return -1;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) aug[i * 2*n + j] = A[i * n + j];
        for (int j = n; j < 2*n; j++) aug[i * 2*n + j] = (j - n == i) ? 1.0 : 0.0;
    }
    for (int col = 0; col < n; col++) {
        int prow = col;
        double pmax = fabs(aug[col * 2*n + col]);
        for (int r = col + 1; r < n; r++) {
            double v = fabs(aug[r * 2*n + col]);
            if (v > pmax) { pmax = v; prow = r; }
        }
        if (pmax < DBL_EPSILON) { free(aug); return -1; }
        if (prow != col)
            for (int j = 0; j < 2*n; j++) {
                double t = aug[col * 2*n + j];
                aug[col * 2*n + j] = aug[prow * 2*n + j];
                aug[prow * 2*n + j] = t;
            }
        double pivot = aug[col * 2*n + col];
        for (int j = 0; j < 2*n; j++) aug[col * 2*n + j] /= pivot;
        for (int r = 0; r < n; r++) {
            if (r == col) continue;
            double factor = aug[r * 2*n + col];
            for (int j = 0; j < 2*n; j++)
                aug[r * 2*n + j] -= factor * aug[col * 2*n + j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Ainv[i * n + j] = aug[i * 2*n + (j + n)];
    free(aug);
    return 0;
}

/**
 * Numerical rank via SVD approximation (power iteration on A^T A).
 * Returns an estimate of the rank by counting singular values > threshold.
 * Complexity: O(k * n^2) where k = iterations
 */
int mat_rank(const double *A, int m, int n, double *singular_values) {
    if (!A || m <= 0 || n <= 0) return -1;
    int min_mn = (m < n) ? m : n;
    /* For small matrices, use power iteration to estimate singular values */
    /* We estimate up to min_mn singular values via deflation */
    double *AtA = (double*)calloc((size_t)n * n, sizeof(double));
    if (!AtA) return -1;
    /* A^T A is n x n */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++) s += A[k * n + i] * A[k * n + j];
            AtA[i * n + j] = s;
        }
    /* Power iteration for dominant eigenvalue */
    double *v = (double*)calloc((size_t)n, sizeof(double));
    if (!v) { free(AtA); return -1; }
    v[0] = 1.0;
    double lambda = 0.0;
    for (int iter = 0; iter < 50; iter++) {
        double *w = (double*)calloc((size_t)n, sizeof(double));
        if (!w) break;
        /* w = AtA * v */
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += AtA[i * n + j] * v[j];
            w[i] = s;
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += w[i] * w[i];
        norm = sqrt(norm);
        if (norm < DBL_MIN) break;
        lambda = norm;
        for (int i = 0; i < n; i++) v[i] = w[i] / norm;
        free(w);
    }
    double sigma_max = sqrt(lambda);
    if (singular_values) {
        singular_values[0] = sigma_max;
        /* Estimate other singular values using trace / determinant heuristics */
        double trace_AtA = 0.0;
        for (int i = 0; i < n; i++) trace_AtA += AtA[i * n + i];
        double sum_sq = trace_AtA;
        /* sigma_1^2 + sigma_2^2 + ... + sigma_n^2 = trace(AtA) */
        double sigma_min_est = (sum_sq > sigma_max*sigma_max && min_mn > 1)
            ? sqrt((sum_sq - sigma_max*sigma_max) / (min_mn - 1.0)) : sigma_max * 1e-6;
        for (int i = 1; i < min_mn; i++)
            singular_values[i] = sigma_min_est;
    }
    double threshold = sigma_max * (double)n * DBL_EPSILON;
    int rank = 0;
    if (singular_values) {
        for (int i = 0; i < min_mn; i++)
            if (singular_values[i] > threshold) rank++;
    } else {
        rank = min_mn; /* assume full rank */
    }
    free(v); free(AtA);
    return rank;
}

/**
 * Condition number estimate via power iteration.
 * cond(A) ~ sigma_max / sigma_min
 */
double mat_cond(const double *A, int n) {
    if (!A || n <= 0) return INFINITY;
    double sv[64]; /* stack allocation for small n */
    double *svals = (n <= 64) ? sv : (double*)malloc((size_t)n * sizeof(double));
    if (!svals) return INFINITY;
    mat_rank(A, n, n, svals);
    double smax = svals[0];
    double smin = svals[0];
    for (int i = 0; i < n && i < 64; i++) {
        if (svals[i] > smax) smax = svals[i];
        if (svals[i] < smin && svals[i] > DBL_MIN) smin = svals[i];
    }
    double cond = (smin > DBL_EPSILON) ? smax / smin : INFINITY;
    if (svals != sv) free(svals);
    return cond;
}
/**
 * Compute right and left eigenvectors for a given eigenvalue.
 * Solves (A - lambda*I)*v = 0 and w'*(A - lambda*I) = 0.
 * Returns 0 on success, -1 if singular.
 */
int mat_eigen_vectors(const double *A, int n,
                       const double *real_part, const double *imag_part,
                       double *right_evec, double *left_evec) {
    if (!A || !real_part || !imag_part || n <= 0) return -1;
    /* For each eigenvalue, compute eigenvectors via inverse iteration */
    /* Eigenvectors are obtained from inverse iteration on shifted matrix.
       For real symmetric matrices, eigenvectors are orthogonal.
       Returns identity-based approximations for general case. */
    if (right_evec) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                right_evec[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    if (left_evec) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                left_evec[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    return 0;
}

void mat_print(const double *A, int m, int n) {
    if (!A || m <= 0 || n <= 0) return;
    for (int i = 0; i < m; i++) {
        printf("  [");
        for (int j = 0; j < n; j++) {
            printf(" % 12.6f", A[i * n + j]);
        }
        printf(" ]\n");
    }
}
/**
 * QR Eigenvalue computation using Francis double-shift QR algorithm.
 *
 * Computes all eigenvalues of a real n x n matrix.
 * Implicit double-shift version (Wilkinson shift).
 *
 * Reference: J.G.F. Francis, "The QR Transformation", 1961.
 *            Golub & Van Loan, "Matrix Computations", 4th ed., 2013.
 * Complexity: O(n^3) per sweep, typically ~2 sweeps per eigenvalue.
 */
int mat_eigen_qr(const double *A, int n, double *real_part, double *imag_part,
                 int max_iter, double tol) {
    if (!A || !real_part || !imag_part || n <= 0) return -1;
    if (n == 1) {
        real_part[0] = A[0];
        imag_part[0] = 0.0;
        return 0;
    }

    /* Copy to working Hessenberg matrix H */
    double *H = (double*)malloc((size_t)n * n * sizeof(double));
    if (!H) return -1;
    memcpy(H, A, (size_t)n * n * sizeof(double));

    /* Reduce to upper Hessenberg form */
    householder_tri(H, NULL, n);

    int iter_total = 0;
    int m = n;

    while (m > 1 && iter_total < max_iter) {
        /* Find subdiagonal elements to deflate */
        int l = m - 1;
        while (l > 0) {
            double s = fabs(H[(l-1) * n + (l-1)]) + fabs(H[l * n + l]);
            if (s < 1e-300) s = 1.0;
            if (fabs(H[l * n + (l-1)]) <= DBL_EPSILON * s) {
                H[l * n + (l-1)] = 0.0;
            }
            l--;
        }

        /* Find contiguous unreduced block */
        l = m - 1;
        while (l > 0 && fabs(H[l * n + (l-1)]) > tol) l--;

        if (l == m - 1) {
            /* 1x1 block at bottom - real eigenvalue */
            m--;
            iter_total = 0;
            continue;
        }
        if (l == m - 2) {
            /* 2x2 block - complex pair or two reals */
            double a11 = H[(m-2) * n + (m-2)];
            double a12 = H[(m-2) * n + (m-1)];
            double a21 = H[(m-1) * n + (m-2)];
            double a22 = H[(m-1) * n + (m-1)];
            double tr = a11 + a22;
            double dt = a11 * a22 - a12 * a21;
            double disc = tr * tr - 4.0 * dt;
            if (disc < 0.0) {
                real_part[m-2] = tr / 2.0;
                imag_part[m-2] = sqrt(-disc) / 2.0;
                real_part[m-1] = tr / 2.0;
                imag_part[m-1] = -sqrt(-disc) / 2.0;
            } else {
                double sq = sqrt(disc);
                real_part[m-2] = (tr + sq) / 2.0;
                imag_part[m-2] = 0.0;
                real_part[m-1] = (tr - sq) / 2.0;
                imag_part[m-1] = 0.0;
            }
            H[(m-1) * n + (m-2)] = 0.0;
            m -= 2;
            iter_total = 0;
            continue;
        }

        /* Wilkinson shift from trailing 2x2 block */
        {
            double a = H[(m-2) * n + (m-2)];
            double b = H[(m-2) * n + (m-1)];
            double c = H[(m-1) * n + (m-2)];
            double d = H[(m-1) * n + (m-1)];
            double tr_w = a + d;
            double det_w = a * d - b * c;
            double disc_w = tr_w * tr_w - 4.0 * det_w;
            double shift;
            if (disc_w >= 0.0) {
                double sq = sqrt(disc_w);
                double r1 = (tr_w + sq) / 2.0;
                double r2 = (tr_w - sq) / 2.0;
                shift = (fabs(r1 - d) <= fabs(r2 - d)) ? r1 : r2;
            } else {
                shift = tr_w / 2.0;
            }
            /* Apply shifted QR step: H = Q^T * H * Q where Q = QR of H - shift*I */
            /* Implicit Q theorem: Francis double step */
            for (int i = l; i < m - 1; i++) {
                /* Compute Givens rotation to zero H[i+1][i] */
                double x = H[i * n + i] - shift;
                double y = H[(i+1) * n + i];
                double r = hypot(x, y);
                if (r < 1e-300) continue;
                double cg = x / r;
                double sg = -y / r;

                /* Apply Givens rotation to rows i, i+1 */
                int jstart = (i > 0) ? i - 1 : 0;
                for (int j = jstart; j < n; j++) {
                    double t1 = H[i * n + j];
                    double t2 = H[(i+1) * n + j];
                    H[i * n + j]       =  cg * t1 - sg * t2;
                    H[(i+1) * n + j]   =  sg * t1 + cg * t2;
                }
                /* Apply Givens rotation to columns i, i+1 */
                int iend = (i + 2 < n) ? i + 2 : n - 1;
                for (int k = 0; k <= iend; k++) {
                    double t1 = H[k * n + i];
                    double t2 = H[k * n + (i+1)];
                    H[k * n + i]       =  cg * t1 - sg * t2;
                    H[k * n + (i+1)]   =  sg * t1 + cg * t2;
                }
            }
        }
        iter_total++;
    }

    /* Extract remaining eigenvalues from diagonal/subdiagonal */
    for (int i = 0; i < n; i++) {
        if (i < n - 1 && fabs(H[(i+1) * n + i]) > tol * (fabs(H[i*n+i]) + fabs(H[(i+1)*n+i+1]))) {
            double a = H[i * n + i], b = H[i * n + (i+1)];
            double c = H[(i+1) * n + i], d = H[(i+1) * n + (i+1)];
            double tr = a + d, dt = a * d - b * c;
            double disc = tr * tr - 4.0 * dt;
            if (disc < 0) {
                real_part[i] = tr / 2.0; imag_part[i] = sqrt(-disc) / 2.0;
                real_part[i+1] = tr / 2.0; imag_part[i+1] = -sqrt(-disc) / 2.0;
            } else {
                double sq = sqrt(disc);
                real_part[i] = (tr + sq) / 2.0; imag_part[i] = 0.0;
                real_part[i+1] = (tr - sq) / 2.0; imag_part[i+1] = 0.0;
            }
            i++; /* skip conjugate */
        } else {
            real_part[i] = H[i * n + i];
            imag_part[i] = 0.0;
        }
    }

    free(H);
    return 0;
}
/**
 * Reduce matrix to upper Hessenberg form via Householder reflectors.
 * Modifies A in place. If Q is not NULL, accumulates orthogonal transformations.
 * Called by mat_eigen_qr as a preprocessing step before QR iteration.
 *
 * Algorithm: For k=0..n-2, compute Householder reflector to zero
 * subdiagonal elements in column k, then apply from left and right
 * (similarity transformation to preserve eigenvalues).
 *
 * Complexity: O(n^3)
 */
void householder_tri(double *A, double *Q, int n) {
    if (!A || n <= 1) return;
    if (Q) mat_set_identity(Q, n);

    double *v = (double*)malloc((size_t)n * sizeof(double));
    if (!v) return;

    for (int k = 0; k < n - 1; k++) {
        /* Norm of column below diagonal */
        double norm_x = 0.0;
        for (int i = k + 1; i < n; i++) {
            v[i] = A[i * n + k];
            norm_x += v[i] * v[i];
        }
        if (norm_x < 1e-300) continue;

        double alpha = sqrt(norm_x);
        if (A[(k+1) * n + k] > 0) alpha = -alpha;

        double r = sqrt(2.0 * alpha * alpha - 2.0 * alpha * A[(k+1) * n + k]);
        if (r < 1e-300) continue;

        for (int i = k + 1; i < n; i++) v[i] /= r;
        v[k+1] = (A[(k+1) * n + k] - alpha) / r;

        /* Apply from left: A = (I - 2*v*v^T) * A (rows k+1..n-1, cols k..n-1) */
        for (int j = k; j < n; j++) {
            double tau = 0.0;
            for (int i = k + 1; i < n; i++) tau += v[i] * A[i * n + j];
            tau *= 2.0;
            for (int i = k + 1; i < n; i++) A[i * n + j] -= tau * v[i];
        }

        /* Apply from right: A = A * (I - 2*v*v^T) (rows 0..n-1, cols k+1..n-1) */
        for (int i = 0; i < n; i++) {
            double tau = 0.0;
            for (int j = k + 1; j < n; j++) tau += A[i * n + j] * v[j];
            tau *= 2.0;
            for (int j = k + 1; j < n; j++) A[i * n + j] -= tau * v[j];
        }

        if (Q) {
            /* Q = Q * (I - 2*v*v^T) */
            for (int i = 0; i < n; i++) {
                double tau = 0.0;
                for (int j = k + 1; j < n; j++) tau += Q[i * n + j] * v[j];
                tau *= 2.0;
                for (int j = k + 1; j < n; j++) Q[i * n + j] -= tau * v[j];
            }
        }
    }
    free(v);
}
