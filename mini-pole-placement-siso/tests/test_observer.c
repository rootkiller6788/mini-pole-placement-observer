/**
 * @file test_observer.c
 * @brief Tests for Luenberger Observer Design
 */
#include "observer.h"
#include "pole_placement.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  Test %s: ", #name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED - %s\n", msg); return; } while(0)

static void test_observer_alloc(void) {
    TEST(observer_alloc);
    observer_gain_t gain = observer_gain_alloc(2);
    assert(gain.n == 2 && gain.L && gain.A_observer && !gain.is_valid);
    observer_gain_free(&gain);
    assert(gain.L == NULL);

    full_order_observer_t obs = full_order_observer_alloc(2);
    assert(obs.n == 2);
    full_order_observer_free(&obs);
    PASS();
}

static void test_observability(void) {
    TEST(observability);
    /* Observable system: A=[0 1; -2 -3], C=[1 0] */
    double A[4] = {0.0, 1.0, -2.0, -3.0};
    double C[2] = {1.0, 0.0};

    observability_t obs = observability_alloc(2);
    int ret = observability_matrix(A, C, 2, &obs);
    assert(ret == 0);
    assert(obs.is_observable);
    printf("det(O)=%.4f ", obs.det);
    assert(fabs(obs.det - 1.0) < 0.01); /* O = [1 0; 0 1], det=1 */

    bool o = is_observable(A, C, 2);
    assert(o);

    observability_free(&obs);
    PASS();
}

static void test_dual_observer_gain(void) {
    TEST(dual_observer_gain);
    /* System: A=[0 1; -2 -3], C=[1 0] */
    double A[4] = {0.0, 1.0, -2.0, -3.0};
    double C[2] = {1.0, 0.0};

    observer_pole_spec_t poles;
    poles.real_part = (double*)calloc(2, sizeof(double));
    poles.imag_part = (double*)calloc(2, sizeof(double));
    poles.n = 2;
    /* Observer poles at -5, -6 (faster than typical controller poles) */
    poles.real_part[0] = -5.0;
    poles.real_part[1] = -6.0;
    poles.imag_part[0] = 0.0;
    poles.imag_part[1] = 0.0;

    observer_gain_t gain = observer_gain_alloc(2);
    int ret = dual_observer_gain_via_ackermann(A, C, 2, &poles, &gain);
    assert(ret == 0);
    assert(gain.is_valid);
    printf("L=[%.4f, %.4f] ", gain.L[0], gain.L[1]);

    /* Check A-L*C eigenvalues */
    double re[2], im[2];
    observer_eigenvalue_check(gain.A_observer, 2, re, im);
    printf("eig=[%.2f, %.2f] ", re[0], re[1]);
    /* Observer poles should be stable (negative real part) */
    int matched = 0;
    for (int i = 0; i < 2; i++) {
        if (re[i] < -1.0 && fabs(im[i]) < 1e-6) matched++;
    }
    assert(matched == 2);

    observer_gain_free(&gain);
    free(poles.real_part); free(poles.imag_part);
    PASS();
}

static void test_full_order_observer(void) {
    TEST(full_order_observer);
    double A[4] = {0.0, 1.0, -2.0, -3.0};
    double B[2] = {0.0, 1.0};
    double C[2] = {1.0, 0.0};
    double L[2] = {8.0, 10.0}; /* Hand-picked for stability */

    full_order_observer_t obs = full_order_observer_alloc(2);
    int ret = full_order_observer_init(A, B, C, 2, L, &obs);
    assert(ret == 0);

    /* Update with measurements */
    double u[1] = {1.0};
    double y[1] = {2.0};
    ret = full_order_observer_update(&obs, u, y, 0.01);
    assert(ret == 0);
    printf("x_hat=[%.4f, %.4f] ", obs.x_hat[0], obs.x_hat[1]);

    full_order_observer_free(&obs);
    PASS();
}

static void test_convergence_rate(void) {
    TEST(convergence_rate);
    /* A-L*C with L such that poles at -5, -6 */
    double Ao[4] = {-8.0, 1.0, -12.0, -3.0};
    double conv, settle;
    int ret = observer_convergence_rate(Ao, 2, &conv, &settle);
    assert(ret == 0);
    printf("conv=%.2f, settle=%.2f ", conv, settle);
    assert(conv > 0.0);
    assert(settle > 0.0);
    PASS();
}

int main(void) {
    printf("=== Observer Design Tests ===\n");
    test_observer_alloc();
    test_observability();
    test_dual_observer_gain();
    test_full_order_observer();
    test_convergence_rate();
    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
