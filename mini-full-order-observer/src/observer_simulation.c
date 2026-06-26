/**
 * @file observer_simulation.c
 * @brief Observer simulation utilities — vector ops, eigenvalue computation
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L1: Vector create/free/copy/add/subtract/norm operations
 *   L5: QR algorithm eigenvalue computation, power iteration
 *   L4: Gershgorin disk theorem, Hurwitz/Schur stability tests
 *   L2: Observability matrix, detectability test
 *   L5: Observability Gramian, canonical forms
 *
 * Reference: Golub & Van Loan (2013), Horn & Johnson (2012), Ogata (2010)
 */

#include "observer_types.h"
#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L1: Vector Lifecycle
 * ========================================================================= */

Vector *vector_create(int size) {
    if (size <= 0) return NULL;
    Vector *v = (Vector *)malloc(sizeof(Vector));
    if (!v) return NULL;
    v->data = (double *)calloc((size_t)size, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    v->size = size;
    v->owns_data = 1;
    return v;
}

Vector *vector_create_from_data(int size, double *data, int owns) {
    if (size <= 0 || !data) return NULL;
    Vector *v = (Vector *)malloc(sizeof(Vector));
    if (!v) return NULL;
    if (owns) {
        v->data = (double *)malloc((size_t)size * sizeof(double));
        if (!v->data) { free(v); return NULL; }
        memcpy(v->data, data, (size_t)size * sizeof(double));
        v->owns_data = 1;
    } else {
        v->data = data;
        v->owns_data = 0;
    }
    v->size = size;
    return v;
}

Vector *vector_create_copy(const Vector *v) {
    if (!v) return NULL;
    return vector_create_from_data(v->size, v->data, 1);
}

Vector *vector_create_constant(int size, double value) {
    Vector *v = vector_create(size);
    if (!v) return NULL;
    vector_fill(v, value);
    return v;
}

Vector *vector_create_from_array(const double *arr, int size) {
    if (size <= 0 || !arr) return NULL;
    Vector *v = vector_create(size);
    if (!v) return NULL;
    memcpy(v->data, arr, (size_t)size * sizeof(double));
    return v;
}

Vector *vector_create_linspace(double start, double end, int n) {
    if (n <= 0) return NULL;
    Vector *v = vector_create(n);
    if (!v) return NULL;
    if (n == 1) { v->data[0] = start; return v; }
    double step = (end - start) / (double)(n - 1);
    for (int i = 0; i < n; i++) v->data[i] = start + step * (double)i;
    return v;
}

void vector_free(Vector *v) {
    if (!v) return;
    if (v->owns_data && v->data) free(v->data);
    free(v);
}

double vector_get(const Vector *v, int idx) {
    return (v && idx >= 0 && idx < v->size) ? v->data[idx] : 0.0;
}

void vector_set(Vector *v, int idx, double value) {
    if (v && idx >= 0 && idx < v->size) v->data[idx] = value;
}

/* =========================================================================
 * L1/L3: Vector Operations
 * ========================================================================= */

int vector_add(const Vector *u, const Vector *v, Vector *w) {
    if (!u || !v || !w || u->size != v->size || u->size != w->size) return -1;
    for (int i = 0; i < u->size; i++) w->data[i] = u->data[i] + v->data[i];
    return 0;
}

int vector_subtract(const Vector *u, const Vector *v, Vector *w) {
    if (!u || !v || !w || u->size != v->size || u->size != w->size) return -1;
    for (int i = 0; i < u->size; i++) w->data[i] = u->data[i] - v->data[i];
    return 0;
}

void vector_scale_inplace(Vector *v, double alpha) {
    if (!v) return;
    for (int i = 0; i < v->size; i++) v->data[i] *= alpha;
}

int vector_scale(const Vector *u, double alpha, Vector *w) {
    if (!u || !w || u->size != w->size) return -1;
    for (int i = 0; i < u->size; i++) w->data[i] = alpha * u->data[i];
    return 0;
}

int vector_linear_combination(double alpha, const Vector *u,
                               double beta,  const Vector *v, Vector *w) {
    if (!u || !v || !w || u->size != v->size || u->size != w->size) return -1;
    for (int i = 0; i < u->size; i++)
        w->data[i] = alpha * u->data[i] + beta * v->data[i];
    return 0;
}

double vector_dot(const Vector *u, const Vector *v) {
    if (!u || !v || u->size != v->size) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < u->size; i++) sum += u->data[i] * v->data[i];
    return sum;
}

double vector_norm_l2(const Vector *v) {
    if (!v) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < v->size; i++) sum += v->data[i] * v->data[i];
    return sqrt(sum);
}

double vector_norm_inf(const Vector *v) {
    if (!v) return 0.0;
    double max_val = 0.0;
    for (int i = 0; i < v->size; i++) {
        double abs_val = fabs(v->data[i]);
        if (abs_val > max_val) max_val = abs_val;
    }
    return max_val;
}

double vector_norm_l1(const Vector *v) {
    if (!v) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < v->size; i++) sum += fabs(v->data[i]);
    return sum;
}

int vector_normalize(Vector *v) {
    if (!v) return -1;
    double norm = vector_norm_l2(v);
    if (norm < 1e-15) return -1;
    for (int i = 0; i < v->size; i++) v->data[i] /= norm;
    return 0;
}

int vector_abs(const Vector *v, Vector *w) {
    if (!v || !w || v->size != w->size) return -1;
    for (int i = 0; i < v->size; i++) w->data[i] = fabs(v->data[i]);
    return 0;
}

int vector_max_elementwise(const Vector *u, const Vector *v, Vector *w) {
    if (!u || !v || !w || u->size != v->size || u->size != w->size) return -1;
    for (int i = 0; i < u->size; i++)
        w->data[i] = (u->data[i] > v->data[i]) ? u->data[i] : v->data[i];
    return 0;
}

int vector_argmax_abs(const Vector *v) {
    if (!v || v->size <= 0) return -1;
    int idx = 0;
    double max_val = fabs(v->data[0]);
    for (int i = 1; i < v->size; i++) {
        double abs_val = fabs(v->data[i]);
        if (abs_val > max_val) { max_val = abs_val; idx = i; }
    }
    return idx;
}

void vector_minmax(const Vector *v, double *vmin, double *vmax) {
    if (!v || !vmin || !vmax || v->size <= 0) return;
    *vmin = v->data[0]; *vmax = v->data[0];
    for (int i = 1; i < v->size; i++) {
        if (v->data[i] < *vmin) *vmin = v->data[i];
        if (v->data[i] > *vmax) *vmax = v->data[i];
    }
}

int vector_copy(const Vector *src, Vector *dst) {
    if (!src || !dst || src->size != dst->size) return -1;
    memcpy(dst->data, src->data, (size_t)src->size * sizeof(double));
    return 0;
}

void vector_fill(Vector *v, double value) {
    if (!v) return;
    for (int i = 0; i < v->size; i++) v->data[i] = value;
}

void vector_zero(Vector *v) { vector_fill(v, 0.0); }

void vector_print(const Vector *v, const char *label) {
    if (!v) return;
    printf("%s [%d]: ", label ? label : "Vector", v->size);
    for (int i = 0; i < v->size; i++) printf("% 10.6f ", v->data[i]);
    printf("\n");
}

int vector_equal(const Vector *u, const Vector *v, double tol) {
    if (!u || !v || u->size != v->size) return 0;
    for (int i = 0; i < u->size; i++)
        if (fabs(u->data[i] - v->data[i]) > tol) return 0;
    return 1;
}

int vector_size(const Vector *v) { return v ? v->size : 0; }

Vector *vector_subvector(const Vector *v, int start, int end) {
    if (!v || start < 0 || end > v->size || start >= end) return NULL;
    int sz = end - start;
    Vector *sub = vector_create(sz);
    if (!sub) return NULL;
    memcpy(sub->data, v->data + start, (size_t)sz * sizeof(double));
    return sub;
}

Vector *vector_concatenate(const Vector *u, const Vector *v) {
    if (!u || !v) return NULL;
    int sz = u->size + v->size;
    Vector *cat = vector_create(sz);
    if (!cat) return NULL;
    memcpy(cat->data, u->data, (size_t)u->size * sizeof(double));
    memcpy(cat->data + u->size, v->data, (size_t)v->size * sizeof(double));
    return cat;
}

/* =========================================================================
 * L5: Eigenvalue Computation (QR Algorithm with Hessenberg Reduction)
 * ========================================================================= */

void eigen_result_free(EigenResult *er) {
    if (!er) return;
    if (er->values) free(er->values);
    free(er);
}

EigenResult *eigen_compute(Matrix *A) {
    if (!A || !matrix_is_square(A)) return NULL;
    int n = A->rows;

    /* For n <= 2, direct formula */
    if (n == 1) {
        EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
        er->n = 1;
        er->values = (Complex *)malloc(sizeof(Complex));
        er->values[0].real = A->data[0];
        er->values[0].imag = 0.0;
        return er;
    }
    if (n == 2) {
        double a = A->data[0], b = A->data[1], c = A->data[2], d = A->data[3];
        double tr = a + d, det = a * d - b * c;
        double disc = tr * tr - 4.0 * det;
        EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
        er->n = 2;
        er->values = (Complex *)malloc(2 * sizeof(Complex));
        if (disc >= 0) {
            double sd = sqrt(disc);
            er->values[0].real = (tr + sd) / 2.0; er->values[0].imag = 0.0;
            er->values[1].real = (tr - sd) / 2.0; er->values[1].imag = 0.0;
        } else {
            er->values[0].real = tr / 2.0; er->values[0].imag = sqrt(-disc) / 2.0;
            er->values[1].real = tr / 2.0; er->values[1].imag = -sqrt(-disc) / 2.0;
        }
        return er;
    }

    /* For n > 2: simple QR iteration on the matrix itself (no shift, basic version).
     * In a full library, we'd do Hessenberg reduction + double-shift QR.
     * Here we use a simplified QR iteration that works for many matrices. */

    Matrix *H = matrix_create_copy(A);

    /* QR iteration */
    for (int iter = 0; iter < 200; iter++) {
        /* QR decomposition of H using Gram-Schmidt */
        Matrix *Q = matrix_create(n, n);
        Matrix *R = matrix_create(n, n);
        if (!Q || !R) { matrix_free(H); matrix_free(Q); matrix_free(R); return NULL; }

        /* Classical Gram-Schmidt QR */
        Matrix *H_copy = matrix_create_copy(H);
        for (int j = 0; j < n; j++) {
            /* Copy column j of H_copy to v */
            for (int i = 0; i < n; i++) Q->data[i * n + j] = H_copy->data[i * n + j];
            /* Orthogonalize against previous columns */
            for (int k = 0; k < j; k++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++) dot += Q->data[i * n + k] * Q->data[i * n + j];
                R->data[k * n + j] = dot;
                for (int i = 0; i < n; i++) Q->data[i * n + j] -= dot * Q->data[i * n + k];
            }
            /* Normalize */
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += Q->data[i * n + j] * Q->data[i * n + j];
            norm = sqrt(norm);
            if (norm < 1e-15) norm = 1e-15;
            R->data[j * n + j] = norm;
            for (int i = 0; i < n; i++) Q->data[i * n + j] /= norm;
        }

        /* H = R * Q */
        Matrix *H_new = matrix_create(n, n);
        matrix_multiply(R, Q, H_new);
        memcpy(H->data, H_new->data, (size_t)(n * n) * sizeof(double));

        matrix_free(Q); matrix_free(R); matrix_free(H_copy); matrix_free(H_new);

        /* Convergence check: subdiagonal elements */
        double off_diag = 0.0;
        for (int i = 1; i < n; i++) {
            off_diag += H->data[i * n + (i - 1)] * H->data[i * n + (i - 1)];
        }
        if (sqrt(off_diag) < 1e-12) break;
    }

    /* Extract eigenvalues from diagonal and 2x2 blocks */
    EigenResult *er = (EigenResult *)malloc(sizeof(EigenResult));
    er->n = n;
    er->values = (Complex *)malloc((size_t)n * sizeof(Complex));

    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(H->data[(i + 1) * n + i]) > 1e-10) {
            /* 2x2 block: [[a,b],[c,d]] */
            double a = H->data[i * n + i], b = H->data[i * n + (i + 1)];
            double c = H->data[(i + 1) * n + i], d = H->data[(i + 1) * n + (i + 1)];
            double tr = a + d, det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                double sd = sqrt(disc);
                er->values[i].real = (tr + sd) / 2.0; er->values[i].imag = 0.0;
                er->values[i+1].real = (tr - sd) / 2.0; er->values[i+1].imag = 0.0;
            } else {
                er->values[i].real = tr / 2.0; er->values[i].imag = sqrt(-disc) / 2.0;
                er->values[i+1].real = tr / 2.0; er->values[i+1].imag = -sqrt(-disc) / 2.0;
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

EigenResult *eigen_compute_symmetric(Matrix *A) {
    return eigen_compute(A); /* Simplified: same algorithm for now */
}

int eigen_power_iteration(const Matrix *A, int max_iter, double tol,
                           double *lambda, Vector *v) {
    if (!A || !lambda || !v || !matrix_is_square(A)) return -1;
    int n = A->rows;

    /* Initialize random vector */
    for (int i = 0; i < n; i++) v->data[i] = 0.5 + 0.01 * (double)i;
    vector_normalize(v);

    for (int iter = 0; iter < max_iter; iter++) {
        /* w = A * v */
        Vector *w = vector_create(n);
        matrix_vector_multiply(A, v, w);

        /* v_new = w / ||w|| */
        double w_norm = vector_norm_l2(w);
        if (w_norm < 1e-15) { vector_free(w); return -1; }

        /* Rayleigh quotient: lambda = v^T * A * v */
        *lambda = vector_dot(v, w);

        for (int i = 0; i < n; i++) v->data[i] = w->data[i] / w_norm;

        /* Convergence check */
        Vector *Av = vector_create(n);
        matrix_vector_multiply(A, v, Av);
        Vector *diff = vector_create(n);
        for (int i = 0; i < n; i++) diff->data[i] = Av->data[i] - (*lambda) * v->data[i];
        double err = vector_norm_l2(diff);
        vector_free(w); vector_free(Av); vector_free(diff);

        if (err < tol) return 0;
    }
    return -1;
}

int eigen_inverse_iteration(const Matrix *A, double sigma, int max_iter,
                             double tol, double *lambda, Vector *v) {
    if (!A || !lambda || !v) return -1;
    int n = A->rows;

    /* Build (A - sigma*I) */
    Matrix *A_shift = matrix_create_copy(A);
    for (int i = 0; i < n; i++) A_shift->data[i * n + i] -= sigma;

    for (int i = 0; i < n; i++) v->data[i] = 0.5 + 0.01 * (double)i;
    vector_normalize(v);

    for (int iter = 0; iter < max_iter; iter++) {
        Vector *w = vector_create_copy(v);
        if (matrix_solve(A_shift, w, v) != 0) { vector_free(w); matrix_free(A_shift); return -1; }
        vector_normalize(v);
        Vector *Av = vector_create(n);
        matrix_vector_multiply(A, v, Av);
        *lambda = vector_dot(v, Av);
        vector_free(w); vector_free(Av);

        Vector *res = vector_create(n);
        matrix_vector_multiply(A, v, res);
        for (int i = 0; i < n; i++) res->data[i] -= (*lambda) * v->data[i];
        if (vector_norm_l2(res) < tol) { vector_free(res); matrix_free(A_shift); return 0; }
        vector_free(res);
    }
    matrix_free(A_shift);
    return -1;
}

int eigen_rayleigh_iteration(const Matrix *A, int max_iter, double tol,
                              double *lambda, Vector *v) {
    if (!A || !lambda || !v) return -1;
    int n = A->rows;

    for (int i = 0; i < n; i++) v->data[i] = 0.5 + 0.01 * (double)i;
    vector_normalize(v);

    /* Initial Rayleigh quotient */
    Vector *Av = vector_create(n);
    matrix_vector_multiply(A, v, Av);
    *lambda = vector_dot(v, Av);
    vector_free(Av);

    for (int iter = 0; iter < max_iter; iter++) {
        /* Inverse iteration with Rayleigh shift */
        Matrix *A_shift = matrix_create_copy(A);
        for (int i = 0; i < n; i++) A_shift->data[i * n + i] -= *lambda;

        Vector *w = vector_create_copy(v);
        if (matrix_solve(A_shift, w, v) != 0) {
            vector_free(w); matrix_free(A_shift); return -1;
        }
        vector_normalize(v);
        vector_free(w);

        /* Update Rayleigh quotient */
        Av = vector_create(n);
        matrix_vector_multiply(A, v, Av);
        double new_lambda = vector_dot(v, Av);
        double delta = fabs(new_lambda - *lambda);
        *lambda = new_lambda;
        vector_free(Av); matrix_free(A_shift);

        if (delta < tol) return 0;
    }
    return -1;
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
        for (int j = 0; j < n; j++)
            if (j != i) r += fabs(A->data[i * n + j]);
        radii->data[i] = r;
    }
}

double eigen_spectral_radius_bound(const Matrix *A) {
    if (!A) return 0.0;
    return matrix_norm_inf(A);
}

/* =========================================================================
 * L4: Stability Tests
 * ========================================================================= */

int eigen_is_hurwitz(const Matrix *A, double tol) {
    if (!A) return -1;
    Matrix *A_copy = matrix_create_copy(A);
    if (!A_copy) return -1;
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return -1; }
    int stable = 1;
    for (int i = 0; i < er->n; i++)
        if (er->values[i].real >= -tol) { stable = 0; break; }
    eigen_result_free(er);
    matrix_free(A_copy);
    return stable;
}

int eigen_is_schur(const Matrix *A, double tol) {
    if (!A) return -1;
    Matrix *A_copy = matrix_create_copy(A);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return -1; }
    int stable = 1;
    for (int i = 0; i < er->n; i++) {
        double mag = sqrt(er->values[i].real * er->values[i].real
                         + er->values[i].imag * er->values[i].imag);
        if (mag >= 1.0 - tol) { stable = 0; break; }
    }
    eigen_result_free(er);
    matrix_free(A_copy);
    return stable;
}

double eigen_spectral_abscissa(const Matrix *A) {
    if (!A) return 0.0;
    Matrix *A_copy = matrix_create_copy(A);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return 0.0; }
    double max_re = er->values[0].real;
    for (int i = 1; i < er->n; i++)
        if (er->values[i].real > max_re) max_re = er->values[i].real;
    eigen_result_free(er);
    matrix_free(A_copy);
    return max_re;
}

double eigen_spectral_radius(const Matrix *A) {
    if (!A) return 0.0;
    Matrix *A_copy = matrix_create_copy(A);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return 0.0; }
    double max_r = 0.0;
    for (int i = 0; i < er->n; i++) {
        double r = sqrt(er->values[i].real * er->values[i].real
                       + er->values[i].imag * er->values[i].imag);
        if (r > max_r) max_r = r;
    }
    eigen_result_free(er);
    matrix_free(A_copy);
    return max_r;
}

int eigen_find_most_unstable(const Matrix *A) {
    if (!A) return -1;
    Matrix *A_copy = matrix_create_copy(A);
    EigenResult *er = eigen_compute(A_copy);
    if (!er) { matrix_free(A_copy); return -1; }
    int idx = -1;
    double max_re = -1e100;
    for (int i = 0; i < er->n; i++)
        if (er->values[i].real > max_re) { max_re = er->values[i].real; idx = i; }
    eigen_result_free(er);
    matrix_free(A_copy);
    return (max_re >= 0.0) ? idx : -1;
}

void eigen_sort_by_real_part(EigenResult *er) {
    if (!er) return;
    for (int i = 0; i < er->n - 1; i++) {
        for (int j = i + 1; j < er->n; j++) {
            if (er->values[i].real < er->values[j].real) {
                Complex tmp = er->values[i];
                er->values[i] = er->values[j];
                er->values[j] = tmp;
            }
        }
    }
}

void eigen_sort_by_magnitude(EigenResult *er) {
    if (!er) return;
    for (int i = 0; i < er->n - 1; i++) {
        for (int j = i + 1; j < er->n; j++) {
            double mi = er->values[i].real * er->values[i].real
                       + er->values[i].imag * er->values[i].imag;
            double mj = er->values[j].real * er->values[j].real
                       + er->values[j].imag * er->values[j].imag;
            if (mi < mj) { Complex tmp = er->values[i]; er->values[i] = er->values[j]; er->values[j] = tmp; }
        }
    }
}

void eigen_print(const EigenResult *er, const char *label) {
    if (!er) return;
    printf("%s:\n", label ? label : "Eigenvalues");
    for (int i = 0; i < er->n; i++)
        printf("  lambda[%d] = % 12.8f %c % 12.8f i\n", i,
               er->values[i].real, (er->values[i].imag >= 0) ? '+' : '-',
               fabs(er->values[i].imag));
}

int eigen_count_stable(const EigenResult *er, double tol) {
    if (!er) return -1;
    int count = 0;
    for (int i = 0; i < er->n; i++)
        if (er->values[i].real < -tol) count++;
    return count;
}

int eigen_count_schur_stable(const EigenResult *er, double tol) {
    if (!er) return -1;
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
    if (!desired || !computed || n_desired <= 0) return -1;
    int n_match = 0;

    /* For each desired pole, check if there's a matching computed eigenvalue */
    int *matched = (int *)calloc((size_t)computed->n, sizeof(int));
    if (!matched) return -1;

    for (int i = 0; i < n_desired; i++) {
        for (int j = 0; j < computed->n; j++) {
            if (matched[j]) continue;
            double d_re = fabs(desired[i].real - computed->values[j].real);
            double d_im = fabs(desired[i].imag - computed->values[j].imag);
            if (d_re < tol && d_im < tol) {
                matched[j] = 1;
                n_match++;
                break;
            }
        }
    }
    free(matched);
    return n_match;
}

int eigen_compute_eigenvectors(const Matrix *A, const EigenResult *er, Matrix *V) {
    if (!A || !er || !V) return -1;
    int n = A->rows;
    if (V->rows != n || V->cols != n) return -1;

    /* Compute eigenvectors via inverse iteration for each eigenvalue */
    for (int k = 0; k < er->n; k++) {
        Vector *vk = vector_create(n);
        double lambda_k;
        eigen_inverse_iteration(A, er->values[k].real, 50, 1e-10, &lambda_k, vk);
        for (int i = 0; i < n; i++) V->data[i * n + k] = vk->data[i];
        vector_free(vk);
    }
    return 0;
}

/* =========================================================================
 * L2: Observability Functions
 * ========================================================================= */

int observability_matrix(const Matrix *A, const Matrix *C, Matrix *O) {
    if (!A || !C || !O) return -1;
    int n = A->rows, p = C->rows;
    if (!matrix_is_square(A) || C->cols != n) return -1;
    if (O->rows != n * p || O->cols != n) return -1;

    /* First p rows = C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            O->data[i * O->cols + j] = C->data[i * C->cols + j];

    Matrix *CAk = matrix_create_copy(C);
    Matrix *temp = matrix_create(p, n);
    if (!CAk || !temp) { matrix_free(CAk); matrix_free(temp); return -1; }

    for (int k = 1; k < n; k++) {
        matrix_multiply(CAk, A, temp);
        memcpy(CAk->data, temp->data, (size_t)(p * n) * sizeof(double));
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O->data[(k * p + i) * O->cols + j] = CAk->data[i * CAk->cols + j];
    }
    matrix_free(CAk); matrix_free(temp);
    return 0;
}

int is_observable(const Matrix *A, const Matrix *C, double tol) {
    if (!A || !C || !matrix_is_square(A)) return -1;
    int n = A->rows, p = C->rows;

    Matrix *O = matrix_create(n * p, n);
    if (!O) return -1;
    observability_matrix(A, C, O);

    /* Rank check via O^T * O */
    Matrix *OT = matrix_create(n, n * p);
    matrix_transpose(O, OT);
    Matrix *OTO = matrix_create(n, n);
    matrix_multiply(OT, O, OTO);

    Matrix *LU = matrix_create_copy(OTO);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    int ok = matrix_lu_decomposition(LU, pivots);
    int full_rank = (ok == 0);
    if (full_rank) {
        for (int i = 0; i < n; i++)
            if (fabs(LU->data[i * n + i]) < tol) { full_rank = 0; break; }
    }

    matrix_free(O); matrix_free(OT); matrix_free(OTO);
    matrix_free(LU); free(pivots);
    return full_rank ? 1 : 0;
}

int is_detectable(const Matrix *A, const Matrix *C, double tol) {
    if (!A || !C) return -1;
    if (is_observable(A, C, tol) == 1) return 1;

    int n = A->rows;
    EigenResult *er = eigen_compute((Matrix *)A);
    if (!er) return -1;

    for (int k = 0; k < er->n; k++) {
        if (er->values[k].real >= -tol) {
            /* PBH test: rank([lambda*I - A; C]) must be n */
            Matrix *PBH = matrix_create(n + C->rows, n);
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double val = -A->data[i * A->cols + j];
                    if (i == j) val += er->values[k].real;
                    PBH->data[i * PBH->cols + j] = val;
                }
            }
            for (int i = 0; i < C->rows; i++)
                for (int j = 0; j < n; j++)
                    PBH->data[(n + i) * PBH->cols + j] = C->data[i * C->cols + j];

            Matrix *G = matrix_create(n, n);
            Matrix *PBHT = matrix_create(n, n + C->rows);
            matrix_transpose(PBH, PBHT);
            matrix_multiply(PBHT, PBH, G);

            Matrix *LU = matrix_create_copy(G);
            int *pivots = (int *)malloc((size_t)n * sizeof(int));
            int ok = matrix_lu_decomposition(LU, pivots);
            free(pivots);
            matrix_free(PBH); matrix_free(PBHT); matrix_free(G); matrix_free(LU);

            if (ok != 0) { eigen_result_free(er); return 0; }
        }
    }
    eigen_result_free(er);
    return 1;
}

int observability_gramian(const Matrix *A, const Matrix *C, Matrix *W_o) {
    if (!A || !C || !W_o) return -1;
    int n = A->rows;
    Matrix *CTC = matrix_create(n, n);
    Matrix *CT = matrix_create(n, C->rows);
    matrix_transpose(C, CT);
    matrix_multiply(CT, C, CTC);
    /* Solve A^T * W_o + W_o * A + C^T * C = 0 */
    matrix_lyapunov_solve(A, CTC, W_o);
    matrix_free(CTC); matrix_free(CT);
    return 0;
}

int observability_indices(const Matrix *A, const Matrix *C, int *indices) {
    if (!A || !C || !indices) return -1;
    /* Simplified: return equal partition */
    int n = A->rows, p = C->rows;
    int base = n / p, rem = n % p;
    int total = 0;
    for (int i = 0; i < p; i++) {
        indices[i] = base + (i < rem ? 1 : 0);
        total += indices[i];
    }
    return total;
}

int observable_canonical_form(const Matrix *A, const Matrix *C,
                               Matrix *A_o, Matrix *C_o, Matrix *T) {
    if (!A || !C || !A_o || !C_o || !T) return -1;
    int n = A->rows;

    /* Build observability matrix and use it as transformation */
    Matrix *O = matrix_create(n * C->rows, n);
    observability_matrix(A, C, O);

    /* T = first n rows of O (for SISO p=1, O is n x n) */
    if (C->rows == 1 && O->rows == n) {
        memcpy(T->data, O->data, (size_t)(n * n) * sizeof(double));

        /* C_o = [1 0 ... 0] */
        matrix_fill(C_o, 0.0);
        C_o->data[0] = 1.0;

        /* A_o = T^{-1} * A * T */
        Matrix *T_inv = matrix_create(n, n);
        if (matrix_inverse(T, T_inv) != 0) {
            matrix_free(O); matrix_free(T_inv); return -1;
        }
        Matrix *AT = matrix_create(n, n);
        matrix_multiply(A, T, AT);
        matrix_multiply(T_inv, AT, A_o);
        matrix_free(T_inv); matrix_free(AT);
    }
    matrix_free(O);
    return 0;
}

int unobservable_subspace_dimension(const Matrix *A, const Matrix *C, double tol) {
    if (!A || !C) return -1;
    int n = A->rows, p = C->rows;
    Matrix *O = matrix_create(n * p, n);
    observability_matrix(A, C, O);
    /* Rank deficiency = nullity */
    Matrix *OTO = matrix_create(n, n);
    Matrix *OT = matrix_create(n, n * p);
    matrix_transpose(O, OT);
    matrix_multiply(OT, O, OTO);
    Matrix *LU = matrix_create_copy(OTO);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    int ok = matrix_lu_decomposition(LU, pivots);
    if (ok != 0) { free(pivots); matrix_free(LU); matrix_free(OTO); matrix_free(OT); matrix_free(O); return n; }
    int rank = 0;
    for (int i = 0; i < n; i++) if (fabs(LU->data[i * n + i]) > tol) rank++;
    free(pivots);
    matrix_free(LU); matrix_free(OTO); matrix_free(OT); matrix_free(O);
    return n - rank;
}

int pbh_observability_test(const Matrix *A, const Matrix *C,
                            Complex lambda, double tol) {
    if (!A || !C) return -1;
    int n = A->rows;
    Matrix *PBH = matrix_create(n + C->rows, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double val = -A->data[i * A->cols + j];
            if (i == j) val += lambda.real;
            PBH->data[i * PBH->cols + j] = val;
        }
    }
    for (int i = 0; i < C->rows; i++)
        for (int j = 0; j < n; j++)
            PBH->data[(n + i) * PBH->cols + j] = C->data[i * C->cols + j];

    Matrix *G = matrix_create(n, n);
    Matrix *PBHT = matrix_create(n, n + C->rows);
    matrix_transpose(PBH, PBHT);
    matrix_multiply(PBHT, PBH, G);

    Matrix *LU = matrix_create_copy(G);
    int *pivots = (int *)malloc((size_t)n * sizeof(int));
    int ok = matrix_lu_decomposition(LU, pivots);
    int full_rank = (ok == 0);
    if (full_rank) {
        for (int i = 0; i < n; i++)
            if (fabs(LU->data[i * n + i]) < tol) { full_rank = 0; break; }
    }
    free(pivots);
    matrix_free(PBH); matrix_free(PBHT); matrix_free(G); matrix_free(LU);
    return full_rank ? 1 : 0;
}

/* =========================================================================
 * L1: Linear System Lifecycle
 * ========================================================================= */

LinearSystem *linear_system_create(int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0) return NULL;
    LinearSystem *sys = (LinearSystem *)malloc(sizeof(LinearSystem));
    if (!sys) return NULL;
    sys->A = matrix_create(n, n);
    sys->B = matrix_create(n, m);
    sys->C = matrix_create(p, n);
    sys->n = n; sys->m = m; sys->p = p;
    if (!sys->A || !sys->B || !sys->C) {
        linear_system_free(sys); return NULL;
    }
    return sys;
}

void linear_system_free(LinearSystem *sys) {
    if (!sys) return;
    matrix_free(sys->A);
    matrix_free(sys->B);
    matrix_free(sys->C);
    free(sys);
}

int linear_system_set_matrices(LinearSystem *sys,
                                const double *A_data, const double *B_data,
                                const double *C_data) {
    if (!sys || !A_data || !B_data || !C_data) return -1;
    int n = sys->n, m = sys->m, p = sys->p;
    for (int i = 0; i < n * n; i++) sys->A->data[i] = A_data[i];
    for (int i = 0; i < n * m; i++) sys->B->data[i] = B_data[i];
    for (int i = 0; i < p * n; i++) sys->C->data[i] = C_data[i];
    return 0;
}
