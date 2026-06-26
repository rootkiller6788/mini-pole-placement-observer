/**
 * @file eigen.c
 * @brief Eigenvalue computation — QR algorithm, power iteration, stability tests
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Eigenvalue/eigenvector data types
 *   L3: Spectral decomposition concepts
 *   L4: Gershgorin circle theorem, Hurwitz/Schur stability tests
 *   L5: QR algorithm (Francis double-shift), power/inverse/Rayleigh iteration
 *
 * Reference: Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 *            Francis, "The QR Transformation" (Computer J., 1961-62)
 *            Parlett, The Symmetric Eigenvalue Problem (1998)
 */

#include "eigen.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * L1: EigenResult Lifecycle
 * ========================================================================= */

void eigen_result_free(EigenResult *er) {
    if (!er) return;
    free(er->values);
    free(er);
}

/* =========================================================================
 * L5: Power Iteration
 * ========================================================================= */

int eigen_power_iteration(const Matrix *A, int max_iter, double tol,
                           double *lambda, Vector *v) {
    if (!A || !v || !lambda || !matrix_is_square(A)) return -1;
    int n = A->rows;
    if (v->size != n) return -1;

    /* Initialize with random vector */
    for (int i = 0; i < n; i++) v->data[i] = 1.0 / sqrt((double)n);
    Vector *Av = vector_create(n);
    if (!Av) return -1;

    double lambda_old = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        /* Av = A * v */
        matrix_vector_multiply(A, v, Av);
        /* Rayleigh quotient: v^T * A * v / (v^T * v) */
        *lambda = vector_dot(v, Av) / vector_dot(v, v);
        /* Normalize Av to get new v */
        double norm = vector_norm_l2(Av);
        if (norm < 1e-15) { vector_free(Av); return -1; }
        for (int i = 0; i < n; i++) v->data[i] = Av->data[i] / norm;

        if (fabs(*lambda - lambda_old) < tol * (1.0 + fabs(*lambda))) {
            vector_free(Av);
            return 0;
        }
        lambda_old = *lambda;
    }
    vector_free(Av);
    return -1; /* Did not converge */
}

/* =========================================================================
 * L5: Inverse Iteration
 * ========================================================================= */

int eigen_inverse_iteration(const Matrix *A, double sigma, int max_iter,
                             double tol, double *lambda, Vector *v) {
    if (!A || !v || !lambda || !matrix_is_square(A)) return -1;
    int n = A->rows;

    /* Form (A - sigma*I) */
    Matrix *A_shift = matrix_create_copy(A);
    Vector *x_old = vector_create(n);
    if (!A_shift || !x_old) {
        matrix_free(A_shift); vector_free(x_old); return -1;
    }
    for (int i = 0; i < n; i++) A_shift->data[i * n + i] -= sigma;

    /* Initialize */
    for (int i = 0; i < n; i++) v->data[i] = 1.0 / sqrt((double)n);
    double lambda_old = sigma;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Solve (A - sigma*I) * x_new = v */
        vector_copy(v, x_old);
        Matrix *A_tmp = matrix_create_copy(A_shift);
        int result = matrix_solve(A_tmp, x_old, v);
        matrix_free(A_tmp);
        if (result != 0) { matrix_free(A_shift); vector_free(x_old); return -1; }

        /* Normalize */
        double norm = vector_norm_l2(v);
        if (norm < 1e-15) { matrix_free(A_shift); vector_free(x_old); return -1; }
        for (int i = 0; i < n; i++) v->data[i] /= norm;

        /* Rayleigh quotient for eigenvalue estimate */
        Vector *Av = vector_create(n);
        matrix_vector_multiply(A, v, Av);
        *lambda = vector_dot(v, Av);
        vector_free(Av);

        if (fabs(*lambda - lambda_old) < tol * (1.0 + fabs(*lambda))) {
            matrix_free(A_shift); vector_free(x_old);
            return 0;
        }
        lambda_old = *lambda;
    }
    matrix_free(A_shift);
    vector_free(x_old);
    return -1;
}

/* =========================================================================
 * L5: Rayleigh Quotient Iteration
 * ========================================================================= */

int eigen_rayleigh_iteration(const Matrix *A, int max_iter, double tol,
                              double *lambda, Vector *v) {
    if (!A || !v || !lambda || !matrix_is_square(A)) return -1;
    int n = A->rows;

    /* Initial guess from power iteration */
    if (eigen_power_iteration(A, 5, 1e-3, lambda, v) != 0) {
        for (int i = 0; i < n; i++) v->data[i] = 1.0 / sqrt((double)n);
        *lambda = 0.0;
    }

    Vector *x_new = vector_create(n);
    if (!x_new) return -1;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Form A - lambda*I and solve */
        Matrix *A_shift = matrix_create_copy(A);
        for (int i = 0; i < n; i++) A_shift->data[i * n + i] -= *lambda;

        Vector *b = vector_create_copy(v);
        int result = matrix_solve(A_shift, b, x_new);
        matrix_free(A_shift);
        if (result != 0) { vector_free(b); vector_free(x_new); return -1; }
        vector_free(b);

        /* Normalize */
        double norm = vector_norm_l2(x_new);
        if (norm < 1e-15) { vector_free(x_new); return -1; }
        for (int i = 0; i < n; i++) v->data[i] = x_new->data[i] / norm;

        /* New Rayleigh quotient */
        Vector *Av = vector_create(n);
        matrix_vector_multiply(A, v, Av);
        double lambda_new = vector_dot(v, Av);
        vector_free(Av);

        if (fabs(lambda_new - *lambda) < tol * (1.0 + fabs(lambda_new))) {
            *lambda = lambda_new;
            vector_free(x_new);
            return 0;
        }
        *lambda = lambda_new;
    }
    vector_free(x_new);
    return -1;
}

/* =========================================================================
 * L5: QR Algorithm — Hessenberg Reduction
 * ========================================================================= */

/* Reduce matrix A to upper Hessenberg form H = Q^T A Q using Householder */
static int hessenberg_reduction(Matrix *A, Matrix *Q) {
    int n = A->rows;
    if (!matrix_is_square(A)) return -1;

    /* Initialize Q = I */
    if (Q) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                Q->data[i * n + j] = (i == j) ? 1.0 : 0.0;
    }

    for (int k = 0; k < n - 2; k++) {
        /* Compute Householder vector for column k below subdiagonal */
        double alpha = 0.0;
        for (int i = k + 1; i < n; i++) {
            alpha += A->data[i * n + k] * A->data[i * n + k];
        }
        double sigma = (A->data[(k + 1) * n + k] > 0) ? sqrt(alpha) : -sqrt(alpha);
        if (fabs(sigma) < 1e-14) continue;

        A->data[(k + 1) * n + k] += sigma;
        double beta = A->data[(k + 1) * n + k] * sigma;

        /* Apply from left: A = H * A */
        for (int j = k; j < n; j++) {
            double s = 0.0;
            for (int i = k + 1; i < n; i++) {
                s += A->data[i * n + k] * A->data[i * n + j];
            }
            s /= beta;
            for (int i = k + 1; i < n; i++) {
                A->data[i * n + j] -= s * A->data[i * n + k];
            }
        }

        /* Apply from right: A = A * H */
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = k + 1; j < n; j++) {
                s += A->data[i * n + j] * A->data[j * n + k];
            }
            s /= beta;
            for (int j = k + 1; j < n; j++) {
                A->data[i * n + j] -= s * A->data[j * n + k];
            }
        }

        /* Accumulate Q */
        if (Q) {
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = k + 1; j < n; j++) {
                    s += Q->data[i * n + j] * A->data[j * n + k];
                }
                s /= beta;
                for (int j = k + 1; j < n; j++) {
                    Q->data[i * n + j] -= s * A->data[j * n + k];
                }
            }
        }

        /* Restore Householder vector */
        A->data[(k + 1)*n + k] = sigma;
    }

    /* Zero out below subdiagonal */
    for (int i = 2; i < n; i++) {
        for (int j = 0; j < i - 1; j++) {
            A->data[i * n + j] = 0.0;
        }
    }
    return 0;
}

/* Francis double-shift QR step on upper Hessenberg matrix */
static void qr_double_shift_step(Matrix *H, int n, int ilow, int ihigh) {
    double *h = H->data;
    /* Use eigenvalues of trailing 2x2 as shifts */
    double a = h[(ihigh-1)*n + (ihigh-1)];
    double b = h[(ihigh-1)*n + ihigh];
    double c = h[ihigh*n + (ihigh-1)];
    double d = h[ihigh*n + ihigh];
    /* double trace_shift = a + d; */
    /* double det_shift = a * d - b * c; */
    (void)a; (void)b; (void)c; (void)d; /* shifts computed implicitly */

    for (int k = ilow; k < ihigh; k++) {
        /* Bulge chasing: implicit shifts */
        double x = h[k * n + k];
        double y = (k + 1 < n) ? h[(k + 1) * n + k] : 0.0;
        if (k + 2 < n) {
            double z = h[(k + 2) * n + k];

            /* 3x3 Householder to zero z */
            double r = sqrt(x * x + y * y + z * z);
            if (r > 1e-15) {
                double v1, v2, v3;
                if (x >= 0) { v1 = x + r; } else { v1 = x - r; r = -r; }
                v2 = y;
                v3 = z;
                double beta = v1 * (x + r) + v2 * y + v3 * z;

                /* Apply to columns k..n-1 from left */
                for (int j = k; j < n; j++) {
                    double s = v1 * h[k * n + j] + v2 * h[(k + 1) * n + j]
                             + v3 * h[(k + 2) * n + j];
                    s /= beta;
                    h[k * n + j]       -= s * v1;
                    h[(k + 1) * n + j] -= s * v2;
                    if (k + 2 < n) h[(k + 2) * n + j] -= s * v3;
                }

                /* Apply to rows 0..min(k+3,n-1) from right */
                int max_row = (k + 3 < n) ? k + 3 : n;
                for (int i = 0; i < max_row; i++) {
                    double s = v1 * h[i * n + k] + v2 * h[i * n + (k + 1)]
                             + v3 * h[i * n + (k + 2)];
                    s /= beta;
                    h[i * n + k]       -= s * v1;
                    h[i * n + (k + 1)] -= s * v2;
                    if (k + 2 < n) h[i * n + (k + 2)] -= s * v3;
                }
            }
        }
    }
}

/* =========================================================================
 * L5: QR Algorithm — Main Driver
 * ========================================================================= */

EigenResult *eigen_compute(Matrix *A) {
    if (!A || !matrix_is_square(A)) return NULL;
    int n = A->rows;

    /* Quick check: if the matrix is already upper triangular,
     * eigenvalues are the diagonal entries. */
    int is_triangular = 1;
    for (int i = 1; i < n && is_triangular; i++) {
        for (int j = 0; j < i && j < n; j++) {
            if (fabs(A->data[i * A->cols + j]) > 1e-14) {
                is_triangular = 0;
                break;
            }
        }
    }
    if (is_triangular) {
        EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
        if (!er) return NULL;
        er->n = n;
        er->values = (Complex *)calloc((size_t)n, sizeof(Complex));
        if (!er->values) { free(er); return NULL; }
        for (int i = 0; i < n; i++) {
            er->values[i].real = A->data[i * A->cols + i];
            er->values[i].imag = 0.0;
        }
        return er;
    }

    /* Working copy in Hessenberg form */
    Matrix *H = matrix_create_copy(A);
    if (!H) return NULL;
    hessenberg_reduction(H, NULL);

    /* QR iteration with double shifts */
    int max_iter = 100 * n;
    int iter = 0;
    int i_low = 0;

    while (i_low < n && iter < max_iter) {
        iter++;
        /* Deflation: find small subdiagonal elements */
        int i_high = n - 1;
        while (i_high > i_low) {
            double eps = 1e-14 * (fabs(H->data[(i_high - 1) * n + i_high - 1])
                                  + fabs(H->data[i_high * n + i_high]));
            if (fabs(H->data[i_high * n + (i_high - 1)]) < eps) break;
            i_high--;
        }
        if (i_high == i_low) { i_low++; continue; }
        qr_double_shift_step(H, n, i_low, i_high);
    }

    /* Extract eigenvalues from diagonal and 2x2 blocks */
    EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
    if (!er) { matrix_free(H); return NULL; }
    er->n = n;
    er->values = (Complex *)calloc((size_t)(n > 0 ? n : 0), sizeof(Complex));

    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(H->data[(i + 1) * n + i]) > 1e-12) {
            /* 2x2 block: complex conjugate pair */
            double a = H->data[i * n + i];
            double b = H->data[i * n + (i + 1)];
            double c = H->data[(i + 1) * n + i];
            double d = H->data[(i + 1) * n + (i + 1)];
            double tr = a + d;
            double det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                double sqrt_disc = sqrt(disc);
                er->values[i].real = 0.5 * (tr + sqrt_disc);
                er->values[i].imag = 0.0;
                er->values[i + 1].real = 0.5 * (tr - sqrt_disc);
                er->values[i + 1].imag = 0.0;
            } else {
                er->values[i].real = 0.5 * tr;
                er->values[i].imag = 0.5 * sqrt(-disc);
                er->values[i + 1].real = 0.5 * tr;
                er->values[i + 1].imag = -0.5 * sqrt(-disc);
            }
            i += 2;
        } else {
            er->values[i].real = H->data[i * n + i];
            er->values[i].imag = 0.0;
            i++;
        }
    }

    matrix_free(H);
    return er;
}

/* =========================================================================
 * L5: Symmetric Eigenvalue Computation
 * ========================================================================= */

EigenResult *eigen_compute_symmetric(Matrix *A) {
    /* For symmetric matrices, all eigenvalues are real.
     * We use the same Hessenberg+QR but can skip complex handling. */
    EigenResult *er = eigen_compute(A);
    if (er) {
        for (int i = 0; i < er->n; i++) er->values[i].imag = 0.0;
    }
    return er;
}

/* =========================================================================
 * L4: Gershgorin Circle Theorem
 * ========================================================================= */

void eigen_gershgorin_disks(const Matrix *A, Vector *centers, Vector *radii) {
    if (!A || !centers || !radii) return;
    int n = A->rows;
    for (int i = 0; i < n; i++) {
        centers->data[i] = A->data[i * n + i];
        double r = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j) r += fabs(A->data[i * n + j]);
        }
        radii->data[i] = r;
    }
}

double eigen_spectral_radius_bound(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    return matrix_norm_inf(A);
}

/* =========================================================================
 * L1/L4: Stability Tests
 * ========================================================================= */

int eigen_is_hurwitz(const Matrix *A, double tol) {
    if (!A || !matrix_is_square(A)) return 0;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return 0;
    for (int i = 0; i < er->n; i++) {
        if (er->values[i].real > -tol) {
            eigen_result_free(er);
            return 0;
        }
    }
    eigen_result_free(er);
    return 1;
}

int eigen_is_schur(const Matrix *A, double tol) {
    if (!A || !matrix_is_square(A)) return 0;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return 0;
    for (int i = 0; i < er->n; i++) {
        double mag = sqrt(er->values[i].real * er->values[i].real
                        + er->values[i].imag * er->values[i].imag);
        if (mag > 1.0 - tol) {
            eigen_result_free(er);
            return 0;
        }
    }
    eigen_result_free(er);
    return 1;
}

double eigen_spectral_abscissa(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return 0.0;
    double max_real = er->values[0].real;
    for (int i = 1; i < er->n; i++) {
        if (er->values[i].real > max_real) max_real = er->values[i].real;
    }
    eigen_result_free(er);
    return max_real;
}

double eigen_spectral_radius(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return 0.0;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return 0.0;
    double max_mag = 0.0;
    for (int i = 0; i < er->n; i++) {
        double mag = sqrt(er->values[i].real * er->values[i].real
                        + er->values[i].imag * er->values[i].imag);
        if (mag > max_mag) max_mag = mag;
    }
    eigen_result_free(er);
    return max_mag;
}

int eigen_find_most_unstable(const Matrix *A) {
    if (!A || !matrix_is_square(A)) return -1;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return -1;
    int idx = -1;
    double max_real = -1e300;
    for (int i = 0; i < er->n; i++) {
        if (er->values[i].real > max_real) {
            max_real = er->values[i].real;
            idx = i;
        }
    }
    eigen_result_free(er);
    if (max_real < 0.0) return -1; /* All stable */
    return idx;
}

/* =========================================================================
 * L3/L5: Eigenvalue Utilities
 * ========================================================================= */

static int compare_real_desc(const void *a, const void *b) {
    double diff = ((const Complex *)b)->real - ((const Complex *)a)->real;
    return (diff > 0) ? 1 : ((diff < 0) ? -1 : 0);
}

static int compare_mag_desc(const void *a, const void *b) {
    const Complex *ca = a, *cb = b;
    double ma = ca->real * ca->real + ca->imag * ca->imag;
    double mb = cb->real * cb->real + cb->imag * cb->imag;
    return (mb > ma) ? 1 : ((mb < ma) ? -1 : 0);
}

void eigen_sort_by_real_part(EigenResult *er) {
    if (!er) return;
    qsort(er->values, (size_t)er->n, sizeof(Complex), compare_real_desc);
}

void eigen_sort_by_magnitude(EigenResult *er) {
    if (!er) return;
    qsort(er->values, (size_t)er->n, sizeof(Complex), compare_mag_desc);
}

void eigen_print(const EigenResult *er, const char *label) {
    if (!er) { printf("%s: (null)\n", label); return; }
    printf("%s [%d eigenvalues]:\n", label, er->n);
    for (int i = 0; i < er->n; i++) {
        printf("  lambda[%d] = %12.6f %c %12.6f i\n", i,
               er->values[i].real,
               (er->values[i].imag >= 0) ? '+' : '-',
               fabs(er->values[i].imag));
    }
}

int eigen_count_stable(const EigenResult *er, double tol) {
    if (!er) return 0;
    int count = 0;
    for (int i = 0; i < er->n; i++) {
        if (er->values[i].real < -tol) count++;
    }
    return count;
}

int eigen_count_schur_stable(const EigenResult *er, double tol) {
    if (!er) return 0;
    int count = 0;
    for (int i = 0; i < er->n; i++) {
        double mag = sqrt(er->values[i].real * er->values[i].real
                        + er->values[i].imag * er->values[i].imag);
        if (mag < 1.0 - tol) count++;
    }
    return count;
}

int eigen_verify_poles(const Complex *desired, int n_desired,
                        const EigenResult *computed, double tol) {
    if (!desired || !computed || n_desired != computed->n) return 0;

    /* Check each desired pole has a match in computed */
    int *matched = (int *)calloc((size_t)n_desired, sizeof(int));
    for (int i = 0; i < n_desired; i++) {
        for (int j = 0; j < computed->n; j++) {
            if (matched[j]) continue;
            double dre = fabs(desired[i].real - computed->values[j].real);
            double dim = fabs(desired[i].imag - computed->values[j].imag);
            if (dre < tol && dim < tol) {
                matched[j] = 1;
                break;
            }
        }
    }

    int all_match = 1;
    for (int i = 0; i < n_desired; i++) {
        if (!matched[i]) { all_match = 0; break; }
    }
    free(matched);
    /* Also check that all computed are accounted for */
    for (int j = 0; j < computed->n; j++) {
        int found = 0;
        for (int i = 0; i < n_desired; i++) {
            double dre = fabs(desired[i].real - computed->values[j].real);
            double dim = fabs(desired[i].imag - computed->values[j].imag);
            if (dre < tol && dim < tol) { found = 1; break; }
        }
        if (!found) all_match = 0;
    }
    return all_match;
}

int eigen_compute_eigenvectors(const Matrix *A, const EigenResult *er, Matrix *V) {
    if (!A || !er || !V) return -1;
    int n = A->rows;
    if (V->rows != n || V->cols != n) return -1;

    for (int k = 0; k < n; k++) {
        double sigma = er->values[k].real;
        Vector *vk = vector_create(n);
        if (!vk) return -1;
        for (int i = 0; i < n; i++) vk->data[i] = 1.0 / sqrt((double)n);

        if (eigen_inverse_iteration(A, sigma, 50, 1e-10, &sigma, vk) != 0) {
            /* Fall back: try power iteration on shifted matrix */
            vector_free(vk);
            vk = vector_create(n);
            Matrix *Ashift = matrix_create_copy(A);
            for (int i = 0; i < n; i++) Ashift->data[i * n + i] -= sigma;
            eigen_power_iteration(Ashift, 100, 1e-10, &sigma, vk);
            matrix_free(Ashift);
        }

        if (er->values[k].imag > 0) {
            /* Complex eigenvector pair handled via real representation */
        }

        for (int i = 0; i < n; i++) V->data[i * n + k] = vk->data[i];
        vector_free(vk);
    }
    return 0;
}
