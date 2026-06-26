/**
 * @file test_error_dynamics.c
 * @brief Tests for observer error dynamics analysis
 * @module mini-full-order-observer
 */

#include "error_dynamics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-4

static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  [%d] %s... ", test_count, name); } while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)

static void test_error_propagation(void) {
    TEST("error propagation to t=0");
    Matrix *A_obs = matrix_create(2, 2);
    A_obs->data[0] = -1; A_obs->data[3] = -2;
    Vector *e0 = vector_create_from_array((double[]){1.0, 2.0}, 2);
    Vector *et = vector_create(2);
    error_propagation(A_obs, e0, 0.0, et);
    int ok = (fabs(et->data[0] - 1.0) < TOL && fabs(et->data[1] - 2.0) < TOL);
    matrix_free(A_obs); vector_free(e0); vector_free(et);
    CHECK(ok, "e(0) = e0");

    TEST("error propagation decay");
    A_obs = matrix_create(2, 2);
    A_obs->data[0] = -5; A_obs->data[3] = -6;
    e0 = vector_create_from_array((double[]){1.0, 1.0}, 2);
    et = vector_create(2);
    error_propagation(A_obs, e0, 1.0, et);
    /* After 1 second with time constants 0.2 and 0.167, error should be small */
    ok = (vector_norm_l2(et) < 0.1);
    matrix_free(A_obs); vector_free(e0); vector_free(et);
    CHECK(ok, "error decays significantly in 1 second");
}

static void test_convergence_bound(void) {
    TEST("convergence bound for stable system");
    Matrix *A_obs = matrix_create(2, 2);
    A_obs->data[0] = -5; A_obs->data[3] = -6;
    double alpha, M;
    int r = error_convergence_bound(A_obs, &alpha, &M);
    int ok = (r == 0 && alpha > 0.0 && M >= 1.0);
    matrix_free(A_obs);
    CHECK(ok, "convergence rate positive, overshoot >= 1");

    TEST("settling time computation");
    A_obs = matrix_create(2, 2);
    A_obs->data[0] = -5; A_obs->data[3] = -6;
    double t_s = error_settling_time(A_obs, 0.02);
    /* tau = 0.2, ts ~ 3.9*tau = 0.78 seconds */
    ok = (t_s > 0.0 && t_s < 2.0);
    matrix_free(A_obs);
    CHECK(ok, "settling time reasonable");
}

static void test_lyapunov_analysis(void) {
    TEST("Lyapunov matrix computation");
    Matrix *A_obs = matrix_create(2, 2);
    A_obs->data[0] = -3; A_obs->data[1] = 1;
    A_obs->data[2] = 0; A_obs->data[3] = -4;
    Matrix *Q = matrix_create_identity(2);
    Matrix *P = matrix_create(2, 2);
    int r = error_lyapunov_matrix(A_obs, Q, P);
    int ok = (r == 0 && P->data[0] > 0 && P->data[3] > 0);
    matrix_free(A_obs); matrix_free(Q); matrix_free(P);
    CHECK(ok, "P positive definite");

    TEST("exponential stability check");
    A_obs = matrix_create(2, 2);
    A_obs->data[0] = -1; A_obs->data[3] = -2;
    ok = error_is_exponentially_stable(A_obs, TOL);
    matrix_free(A_obs);
    CHECK(ok == 1, "Hurwitz matrix is exponentially stable");

    TEST("unstable system detected");
    A_obs = matrix_create(2, 2);
    A_obs->data[0] = 1; A_obs->data[3] = -2;
    ok = error_is_exponentially_stable(A_obs, TOL);
    matrix_free(A_obs);
    CHECK(ok != 1, "unstable system not exponentially stable");
}

static void test_gain_margin(void) {
    TEST("observer gain margin");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;
    Matrix *L = matrix_create(2, 1);
    L->data[0] = 8; L->data[1] = 14;
    double k_min, k_max;
    int r = error_observer_gain_margin(A, C, L, &k_min, &k_max);
    int ok = (r == 0 && k_min <= 1.0 && k_max >= 1.0);
    matrix_free(A); matrix_free(C); matrix_free(L);
    CHECK(ok, "nominal gain within margin");
}

int main(void) {
    printf("=== mini-full-order-observer: Error Dynamics Tests ===\n\n");

    printf("-- Error Propagation --\n");
    test_error_propagation();

    printf("\n-- Convergence Analysis --\n");
    test_convergence_bound();

    printf("\n-- Lyapunov Analysis --\n");
    test_lyapunov_analysis();

    printf("\n-- Robustness --\n");
    test_gain_margin();

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
