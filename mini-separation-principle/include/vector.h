/**
 * @file vector.h
 * @brief Vector operations used throughout control computations
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Vector type, dot product, norms, cross product
 *   L3: Vector space operations (add, scale, linear combination)
 *
 * Reference: Strang, Linear Algebra and Its Applications (4th Ed, 2005)
 *            Golub & Van Loan, Matrix Computations (4th Ed, 2013)
 */

#ifndef MINI_SEP_PRINCIPLE_VECTOR_H
#define MINI_SEP_PRINCIPLE_VECTOR_H

#include "matrix.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Vector Lifecycle
 * ========================================================================= */

/**
 * @brief Create a vector of given size, initialized to zero.
 */
Vector *vector_create(int size);

/**
 * @brief Create a vector from existing data array.
 */
Vector *vector_create_from_data(int size, double *data, int owns);

/**
 * @brief Create a deep copy of a vector.
 */
Vector *vector_create_copy(const Vector *v);

/**
 * @brief Create a vector filled with a constant value.
 */
Vector *vector_create_constant(int size, double value);

/**
 * @brief Create a vector from an array of doubles.
 */
Vector *vector_create_from_array(const double *arr, int size);

/**
 * @brief Create a vector with linearly spaced values from start to end.
 */
Vector *vector_create_linspace(double start, double end, int n);

/**
 * @brief Free vector memory.
 */
void vector_free(Vector *v);

/* =========================================================================
 * L1: Element Access
 * ========================================================================= */

double vector_get(const Vector *v, int idx);
void vector_set(Vector *v, int idx, double value);
double *vector_ref(Vector *v, int idx);

/* =========================================================================
 * L1/L3: Vector Operations
 * ========================================================================= */

/**
 * @brief w = u + v. Both vectors must be same size.
 */
int vector_add(const Vector *u, const Vector *v, Vector *w);

/**
 * @brief w = u - v.
 */
int vector_subtract(const Vector *u, const Vector *v, Vector *w);

/**
 * @brief v = alpha * v (in-place scaling).
 */
void vector_scale_inplace(Vector *v, double alpha);

/**
 * @brief w = alpha * u (scaled copy).
 */
int vector_scale(const Vector *u, double alpha, Vector *w);

/**
 * @brief Linear combination: w = alpha*u + beta*v.
 */
int vector_linear_combination(double alpha, const Vector *u,
                               double beta,  const Vector *v,
                               Vector *w);

/**
 * @brief Dot product: u · v = Σ u[i]*v[i].
 */
double vector_dot(const Vector *u, const Vector *v);

/**
 * @brief Euclidean (L2) norm: ||v||₂ = sqrt(Σ v[i]²).
 */
double vector_norm_l2(const Vector *v);

/**
 * @brief Infinity norm: ||v||∞ = max_i |v[i]|.
 */
double vector_norm_inf(const Vector *v);

/**
 * @brief 1-norm: ||v||₁ = Σ |v[i]|.
 */
double vector_norm_l1(const Vector *v);

/**
 * @brief Normalize vector to unit length (in-place).
 * @return 0 on success, -1 if vector is zero
 */
int vector_normalize(Vector *v);

/**
 * @brief Element-wise absolute value: w[i] = |v[i]|.
 */
int vector_abs(const Vector *v, Vector *w);

/**
 * @brief Element-wise maximum: w[i] = max(u[i], v[i]).
 */
int vector_max_elementwise(const Vector *u, const Vector *v, Vector *w);

/**
 * @brief Find index of maximum absolute value element.
 */
int vector_argmax_abs(const Vector *v);

/**
 * @brief Find minimum and maximum values in vector.
 */
void vector_minmax(const Vector *v, double *vmin, double *vmax);

/* =========================================================================
 * L3: Vector Utility
 * ========================================================================= */

/**
 * @brief Copy contents from src to dst.
 */
int vector_copy(const Vector *src, Vector *dst);

/**
 * @brief Fill vector with a constant value.
 */
void vector_fill(Vector *v, double value);

/**
 * @brief Set all elements to zero.
 */
void vector_zero(Vector *v);

/**
 * @brief Print vector to stdout.
 */
void vector_print(const Vector *v, const char *label);

/**
 * @brief Compare two vectors within tolerance.
 */
int vector_equal(const Vector *u, const Vector *v, double tol);

/**
 * @brief Get size of vector.
 */
int vector_size(const Vector *v);

/**
 * @brief Extract a subvector from start (inclusive) to end (exclusive).
 */
Vector *vector_subvector(const Vector *v, int start, int end);

/**
 * @brief Concatenate two vectors: result = [u; v].
 */
Vector *vector_concatenate(const Vector *u, const Vector *v);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_VECTOR_H */
