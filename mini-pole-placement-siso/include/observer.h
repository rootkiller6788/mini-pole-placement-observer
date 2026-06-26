#ifndef OBSERVER_H
#define OBSERVER_H
#include <stdbool.h>
#include <stdlib.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double *A; double *B; double *C; double D; int n;
} siso_system_obs_t;

typedef struct {
    double *real_part; double *imag_part; int n;
} observer_pole_spec_t;

typedef struct {
    double *L;
    double *A_observer;
    int     n;
    bool    is_valid;
} observer_gain_t;

typedef struct {
    double *O_matrix;
    double  rank;
    double  det;
    double  sigma_min;
    double  sigma_max;
    double  cond_number;
    int     n;
    bool    is_observable;
} observability_t;

typedef struct {
    double *x_hat;
    double *A;
    double *B;
    double *C;
    double *L;
    double *A_obs;
    double *work;
    int     n;
    int     p;
} full_order_observer_t;

typedef struct {
    double *x_hat;
    double *z;
    double *P;
    double *Q;
    double *R_obs;
    double *z_dot;
    double *work;
    int     n;
    int     p;
    int     n_minus_p;
} reduced_order_observer_t;

typedef struct {
    double *x_hat;
    double *x;
    double *error;
    double  error_norm;
    double *error_history;
    int     n;
    int     steps;
} observer_error_t;

int observability_matrix(const double *A, const double *C, int n, observability_t *obs);
bool is_observable(const double *A, const double *C, int n);

int dual_observer_gain_via_ackermann(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain);

int dual_observer_gain_via_bass_gura(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain);

int full_order_observer_init(
    const double *A, const double *B, const double *C, int n,
    const double *L, full_order_observer_t *obs);

int full_order_observer_update(
    full_order_observer_t *obs,
    const double *u, const double *y, double dt);

int reduced_order_observer_init(
    const double *A, const double *B, const double *C, int n,
    const observer_pole_spec_t *poles,
    reduced_order_observer_t *robs);

int reduced_order_observer_update(
    reduced_order_observer_t *robs,
    const double *u, const double *y, double dt);

int observer_error_analysis(
    const full_order_observer_t *obs,
    const double *x_true,
    double t, double dt,
    observer_error_t *err);

int observer_pole_placement_dual(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    observer_gain_t *gain);

int discrete_observer_gain(
    const double *A, const double *C, int n,
    const observer_pole_spec_t *poles,
    double Ts, observer_gain_t *gain);

int observer_eigenvalue_check(
    const double *A_observer, int n,
    double *real_out, double *imag_out);

int observer_convergence_rate(
    const double *A_observer, int n,
    double *conv_rate, double *settling_time);

void observability_free(observability_t *obs);
void observer_gain_free(observer_gain_t *gain);
void full_order_observer_free(full_order_observer_t *obs);
void reduced_order_observer_free(reduced_order_observer_t *robs);
void observer_error_free(observer_error_t *err);

observability_t          observability_alloc(int n);
observer_gain_t          observer_gain_alloc(int n);
full_order_observer_t    full_order_observer_alloc(int n);
reduced_order_observer_t reduced_order_observer_alloc(int n);
observer_error_t         observer_error_alloc(int n);

#ifdef __cplusplus
}
#endif
#endif
