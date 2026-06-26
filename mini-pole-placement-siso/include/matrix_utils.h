#ifndef MATRIX_UTILS_H
#define MATRIX_UTILS_H
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

void mat_mult(const double *A, const double *B, double *C, int m, int n, int p);
void mat_mult_nn(const double *A, const double *B, double *C, int n);
void mat_add(const double *A, const double *B, double *C, int m, int n);
void mat_sub(const double *A, const double *B, double *C, int m, int n);
void mat_scale(double *A, double alpha, int m, int n);
void mat_transpose(const double *A, double *AT, int m, int n);
void mat_copy(const double *src, double *dst, int m, int n);
void mat_set_identity(double *A, int n);
void mat_set_zero(double *A, int m, int n);

double mat_det(const double *A, int n);
int mat_inv(const double *A, double *Ainv, int n);
int mat_rank(const double *A, int m, int n, double *singular_values);
double mat_cond(const double *A, int n);
double mat_norm_fro(const double *A, int m, int n);
double mat_norm_inf(const double *A, int m, int n);

int mat_eigen_qr(const double *A, int n, double *real_part, double *imag_part,
                 int max_iter, double tol);

int mat_eigen_vectors(const double *A, int n,
                       const double *real_part, const double *imag_part,
                       double *right_evec, double *left_evec);
void householder_tri(double *A, double *Q, int n);
void mat_print(const double *A, int m, int n);

double* mat_alloc(int m, int n);
void mat_free(double *p);

#ifdef __cplusplus
}
#endif
#endif
