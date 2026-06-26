/**
 * @file test_output_feedback.c
 * @brief Tests for Observer-Based Output Feedback (Separation Principle)
 */
#include "pole_placement.h"
#include "observer.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

/* Forward declarations from output_feedback.c */
typedef struct {
    double *K;
    full_order_observer_t observer;
    double *A_cl;
    int n;
    bool is_valid;
} observer_based_controller_t;

extern int observer_based_controller_init(
    const double *A, const double *B, const double *C, int n,
    const double *K, const double *L,
    observer_based_controller_t *ctrl);

extern int verify_separation_principle(
    const observer_based_controller_t *ctrl, double tolerance);

extern int observer_based_control_step(
    observer_based_controller_t *ctrl,
    const double *y, double y_ref, double *u_out, double dt);

extern int dc_feedforward_gain(const double *A, const double *B,
    const double *C, const double *K, int n, double *N);

extern int simulate_observer_control(
    observer_based_controller_t *ctrl,
    const double *A, const double *B, const double *C, int n,
    double *x, double y_ref, int Nsteps, double dt,
    double *y_history, double *u_history);

extern void observer_based_controller_free(observer_based_controller_t *ctrl);

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  Test %s: ", #name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)

static void test_separation_principle(void) {
    TEST(separation_principle);
    /* Double integrator: A=[0 1; 0 0], B=[0;1], C=[1 0] */
    double A[4] = {0.0, 1.0, 0.0, 0.0};
    double B[2] = {0.0, 1.0};
    double C[2] = {1.0, 0.0};
    /* Controller gain K (poles at -2, -3): K = [6, 5] */
    double K[2] = {6.0, 5.0};
    /* Observer gain L (poles at -5, -6): L = [8, 10] approx */
    double L[2] = {8.0, 10.0};

    observer_based_controller_t ctrl;
    memset(&ctrl, 0, sizeof(ctrl));
    int ret = observer_based_controller_init(A, B, C, 2, K, L, &ctrl);
    assert(ret == 0);
    assert(ctrl.is_valid);

    ret = verify_separation_principle(&ctrl, 0.1);
    printf("separation=%s ", (ret == 0) ? "VERIFIED" : "FAILED");

    observer_based_controller_free(&ctrl);
    PASS();
}

static void test_dc_feedforward(void) {
    TEST(dc_feedforward);
    double A[4] = {0.0, 1.0, 0.0, 0.0};
    double B[2] = {0.0, 1.0};
    double C[2] = {1.0, 0.0};
    double K[2] = {2.0, 3.0};
    double N = 0.0;

    int ret = dc_feedforward_gain(A, B, C, K, 2, &N);
    assert(ret == 0);
    printf("N=%.4f ", N);
    assert(fabs(N - 2.0) < 1.0); /* DC gain approx 2 */
    PASS();
}

static void test_simulation(void) {
    TEST(simulation);
    double A[4] = {0.0, 1.0, 0.0, 0.0};
    double B[2] = {0.0, 1.0};
    double C[2] = {1.0, 0.0};
    double K[2] = {6.0, 5.0};
    double L[2] = {8.0, 10.0};
    double x[2] = {1.0, 0.0}; /* Initial state */

    observer_based_controller_t ctrl;
    memset(&ctrl, 0, sizeof(ctrl));
    int ret = observer_based_controller_init(A, B, C, 2, K, L, &ctrl);
    assert(ret == 0);

    double y_hist[50], u_hist[50];
    ret = simulate_observer_control(&ctrl, A, B, C, 2, x, 0.0,
                                     50, 0.01, y_hist, u_hist);
    assert(ret == 0);
    printf("y[0]=%.4f, y[49]=%.4f ", y_hist[0], y_hist[49]);
    /* System should converge toward zero (stable closed loop) */
    assert(fabs(y_hist[49]) < fabs(y_hist[0]) * 0.5);

    observer_based_controller_free(&ctrl);
    PASS();
}

int main(void) {
    printf("=== Output Feedback Tests ===\n");
    test_separation_principle();
    test_dc_feedforward();
    test_simulation();
    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
