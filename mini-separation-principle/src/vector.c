/**
 * @file vector.c
 * @brief Vector operations implementation
 * @module mini-separation-principle
 */

#include "matrix.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * L1: Vector Lifecycle
 * ========================================================================= */

Vector *vector_create(int size) {
    if (size <= 0) return NULL;
    Vector *v = (Vector *)malloc(sizeof(Vector));
    if (!v) return NULL;
    v->size = size;
    v->data = (double *)calloc((size_t)size, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    v->owns_data = 1;
    return v;
}

Vector *vector_create_from_data(int size, double *data, int owns) {
    if (size <= 0 || !data) return NULL;
    Vector *v = (Vector *)malloc(sizeof(Vector));
    if (!v) return NULL;
    v->size = size;
    v->data = data;
    v->owns_data = owns;
    return v;
}

Vector *vector_create_copy(const Vector *v) {
    if (!v) return NULL;
    Vector *copy = vector_create(v->size);
    if (!copy) return NULL;
    memcpy(copy->data, v->data, (size_t)v->size * sizeof(double));
    return copy;
}

Vector *vector_create_constant(int size, double value) {
    Vector *v = vector_create(size);
    if (!v) return NULL;
    for (int i = 0; i < size; i++) v->data[i] = value;
    return v;
}

Vector *vector_create_from_array(const double *arr, int size) {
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
    for (int i = 0; i < n; i++) {
        v->data[i] = start + step * i;
    }
    return v;
}

void vector_free(Vector *v) {
    if (!v) return;
    if (v->owns_data && v->data) free(v->data);
    free(v);
}

/* =========================================================================
 * L1: Element Access
 * ========================================================================= */

double vector_get(const Vector *v, int idx) { return v->data[idx]; }
void vector_set(Vector *v, int idx, double value) { v->data[idx] = value; }
double *vector_ref(Vector *v, int idx) { return &v->data[idx]; }

/* =========================================================================
 * L1/L3: Vector Operations
 * ========================================================================= */

int vector_add(const Vector *u, const Vector *v, Vector *w) {
    if (!u || !v || !w) return -1;
    if (u->size != v->size || w->size != u->size) return -1;
    for (int i = 0; i < u->size; i++) w->data[i] = u->data[i] + v->data[i];
    return 0;
}

int vector_subtract(const Vector *u, const Vector *v, Vector *w) {
    if (!u || !v || !w) return -1;
    if (u->size != v->size || w->size != u->size) return -1;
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
                               double beta,  const Vector *v,
                               Vector *w) {
    if (!u || !v || !w) return -1;
    if (u->size != v->size || w->size != u->size) return -1;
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
    return sqrt(vector_dot(v, v));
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
    if (!u || !v || !w) return -1;
    if (u->size != v->size || w->size != u->size) return -1;
    for (int i = 0; i < u->size; i++)
        w->data[i] = (u->data[i] > v->data[i]) ? u->data[i] : v->data[i];
    return 0;
}

int vector_argmax_abs(const Vector *v) {
    if (!v || v->size == 0) return -1;
    int idx = 0;
    double max_val = fabs(v->data[0]);
    for (int i = 1; i < v->size; i++) {
        double abs_val = fabs(v->data[i]);
        if (abs_val > max_val) { max_val = abs_val; idx = i; }
    }
    return idx;
}

void vector_minmax(const Vector *v, double *vmin, double *vmax) {
    if (!v || v->size == 0) { *vmin = *vmax = 0.0; return; }
    *vmin = *vmax = v->data[0];
    for (int i = 1; i < v->size; i++) {
        if (v->data[i] < *vmin) *vmin = v->data[i];
        if (v->data[i] > *vmax) *vmax = v->data[i];
    }
}

/* =========================================================================
 * L3: Vector Utility
 * ========================================================================= */

int vector_copy(const Vector *src, Vector *dst) {
    if (!src || !dst || src->size != dst->size) return -1;
    memcpy(dst->data, src->data, (size_t)src->size * sizeof(double));
    return 0;
}

void vector_fill(Vector *v, double value) {
    if (!v) return;
    for (int i = 0; i < v->size; i++) v->data[i] = value;
}

void vector_zero(Vector *v) {
    vector_fill(v, 0.0);
}

void vector_print(const Vector *v, const char *label) {
    if (!v) { printf("%s: (null)\n", label); return; }
    printf("%s [%d]:\n  ", label, v->size);
    for (int i = 0; i < v->size; i++) printf("%10.6f ", v->data[i]);
    printf("\n");
}

int vector_equal(const Vector *u, const Vector *v, double tol) {
    if (!u || !v || u->size != v->size) return 0;
    for (int i = 0; i < u->size; i++) {
        if (fabs(u->data[i] - v->data[i]) > tol) return 0;
    }
    return 1;
}

int vector_size(const Vector *v) { return v ? v->size : 0; }

Vector *vector_subvector(const Vector *v, int start, int end) {
    if (!v || start < 0 || end > v->size || start >= end) return NULL;
    int n = end - start;
    Vector *sub = vector_create(n);
    if (!sub) return NULL;
    memcpy(sub->data, v->data + start, (size_t)n * sizeof(double));
    return sub;
}

Vector *vector_concatenate(const Vector *u, const Vector *v) {
    if (!u || !v) return NULL;
    int n = u->size + v->size;
    Vector *w = vector_create(n);
    if (!w) return NULL;
    memcpy(w->data, u->data, (size_t)u->size * sizeof(double));
    memcpy(w->data + u->size, v->data, (size_t)v->size * sizeof(double));
    return w;
}
