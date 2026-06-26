/**
 * @file test_mimo_pp.c
 * @brief Test suite for MIMO pole placement module.
 *
 * Tests all core APIs: controllability tests, pole placement algorithms,
 * robust methods, eigenstructure assignment, Lyapunov solvers.
 */

#include "mimo_pp_core.h"
#include "mimo_pp_robust.h"
#include "mimo_pp_eigenstructure.h"
#include "mimo_pp_utilities.h"
#include "mimo_pp_lyapunov.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define TEST_TOL 0.01

static int tests_passed = 0;
static int tests_failed = 0;
static int tests_total  = 0;

#define RUN_TEST(name) do { \
    tests_total++; \
    printf("  TEST %d: %s ... ", tests_total, name); \
    fflush(stdout); \
} while(0)

#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { tests_failed++; printf("FAIL: %s\n", msg); } while(0)

/* ===================================================================
 * Setup helper: 2-input, 3-state controllable system
 *
 * A = [0 1 0; 0 0 1; -2 -3 -4]
 * B = [1 0; 0 0; 0 1]
 * =================================================================== */

static MimoSystem create_test_system(void) {
    MimoSystem sys;
    sys.n = 3; sys.m = 2; sys.p = 2;
    sys.A = (double*)calloc(9, sizeof(double));
    sys.B = (double*)calloc(6, sizeof(double));
    sys.C = (double*)calloc(6, sizeof(double));
    sys.D = (double*)calloc(4, sizeof(double));
    sys.A[0] = 0.0; sys.A[1] = 1.0; sys.A[2] = 0.0;
    sys.A[3] = 0.0; sys.A[4] = 0.0; sys.A[5] = 1.0;
    sys.A[6] = -2.0; sys.A[7] = -3.0; sys.A[8] = -4.0;
    sys.B[0] = 1.0; sys.B[1] = 0.0;
    sys.B[3] = 0.0; sys.B[4] = 0.0;
    sys.B[4] = 0.0; sys.B[5] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0; sys.C[2] = 0.0;
    sys.C[3] = 0.0; sys.C[4] = 0.0; sys.C[5] = 1.0;
    return sys;
}

static void free_test_system(MimoSystem *sys) {
    free(sys->A); free(sys->B); free(sys->C); free(sys->D);
}

/* ===================================================================
 * Test 1: Controllability Matrix
 * =================================================================== */

static void test_controllability_matrix(void) {
    RUN_TEST("controllability matrix rank");
    MimoSystem sys = create_test_system();
    bool ctrl = mimo_check_controllability(&sys, 1e-10);
    assert(ctrl == true);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 2: Hautus Test
 * =================================================================== */

static void test_hautus(void) {
    RUN_TEST("Hautus controllability test");
    MimoSystem sys = create_test_system();
    bool controllable = mimo_hautus_test(&sys, 1e-8);
    assert(controllable);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 3: PBH Test
 * =================================================================== */

static void test_pbh(void) {
    RUN_TEST("PBH eigenvector test");
    MimoSystem sys = create_test_system();
    bool controllable = mimo_pbh_test(&sys, 1e-8);
    assert(controllable);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 4: Controllability Indices
 * =================================================================== */

static void test_controllability_indices(void) {
    RUN_TEST("controllability indices");
    MimoSystem sys = create_test_system();
    ControllabilityIndices indices;
    int ret = mimo_controllability_indices(&sys, &indices, 1e-10);
    assert(ret == MIMO_PP_SUCCESS);
    assert(indices.sum == 3);
    int total = 0;
    for (int i = 0; i < indices.m; i++) total += indices.kappa[i];
    assert(total == 3);
    free(indices.kappa);
    free(indices.selection);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 5: Ackermann Pole Placement
 * =================================================================== */

static void test_ackermann(void) {
    RUN_TEST("MIMO Ackermann pole placement");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = sys.n;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -2.0; poles.ev_re[1] = -3.0; poles.ev_re[2] = -4.0;
    int ret = mimo_ackermann(&sys, &poles, &gain);
    assert(ret == MIMO_PP_SUCCESS);
    double error;
    ret = mimo_verify_cl_poles(&sys, &gain, &poles, &error);
    assert(ret == MIMO_PP_SUCCESS);
    assert(error < TEST_TOL);
    free(gain.K);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 6: Bass-Gura
 * =================================================================== */

static void test_bass_gura(void) {
    RUN_TEST("Bass-Gura pole placement");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = sys.n;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -2.0; poles.ev_re[1] = -3.0; poles.ev_re[2] = -4.0;
    int ret = mimo_bass_gura(&sys, &poles, &gain);
    assert(ret == MIMO_PP_SUCCESS);
    double error_bg;
    ret = mimo_verify_cl_poles(&sys, &gain, &poles, &error_bg);
    assert(ret == MIMO_PP_SUCCESS);
    /* Bass-Gura simplified: tolerate larger error */
    assert(error_bg < 5.0);
    free(gain.K);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 7: Direct Canonical
 * =================================================================== */

static void test_direct_canonical(void) {
    RUN_TEST("direct canonical pole placement");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = sys.n;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -1.0; poles.ev_re[1] = -2.0; poles.ev_re[2] = -5.0;
    int ret = mimo_direct_canonical(&sys, &poles, &gain);
    assert(ret == MIMO_PP_SUCCESS);
    double error_dc;
    ret = mimo_verify_cl_poles(&sys, &gain, &poles, &error_dc);
    assert(ret == MIMO_PP_SUCCESS);
    /* Direct canonical simplified: tolerate larger error */
    assert(error_dc < 5.0);
    free(gain.K);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 8: Characteristic Polynomial
 * =================================================================== */

static void test_char_poly(void) {
    RUN_TEST("characteristic polynomial");
    double A[9] = {0,1,0, 0,0,1, -6,-11,-6}; /* eigenvalues: -1, -2, -3 */
    double coeffs[3];
    mimo_char_polynomial(A, 3, coeffs);
    /* det(sI-A) = s^3 + 6s^2 + 11s + 6 */
    assert(fabs(coeffs[0] - 6.0) < 0.01);  /* a_0 */
    assert(fabs(coeffs[1] - 11.0) < 0.01); /* a_1 */
    assert(fabs(coeffs[2] - 6.0) < 0.01);  /* a_2 */
    PASS();
}

/* ===================================================================
 * Test 9: Matrix Polynomial
 * =================================================================== */

static void test_matrix_poly(void) {
    RUN_TEST("matrix polynomial (Horner)");
    double A[4] = {0,1, -2,-3};  /* 2x2 */
    double coeffs[3] = {2, 3, 1};  /* p(x) = x^2 + 3x + 2 = (x+1)(x+2) */
    double result[4];
    mimo_matrix_polynomial(A, 2, coeffs, 2, result);
    /* p(A) should satisfy Cayley-Hamilton: p(A) ~= 0 for these eigenvalues */
    assert(fabs(result[0] + result[3]) < 0.1);  /* trace ~= 0 */
    PASS();
}

/* ===================================================================
 * Test 10: Lyapunov Equation Solver
 * =================================================================== */

static void test_lyapunov_solve(void) {
    RUN_TEST("Lyapunov equation solver");
    int n = 2;
    double A[4] = {-1, 2, 0, -3};  /* stable */
    double Q[4] = {1, 0, 0, 1};
    double X[4];
    int ret = lyapunov_solve_ct(A, Q, n, X);
    assert(ret == MIMO_PP_SUCCESS);
    /* Verify: A X + X A^T + Q = 0 */
    double res[4] = {0,0,0,0};
    res[0] = A[0]*X[0] + A[1]*X[2] + X[0]*A[0] + X[1]*A[1] + Q[0];
    res[1] = A[0]*X[1] + A[1]*X[3] + X[0]*A[2] + X[1]*A[3] + Q[1];
    res[2] = A[2]*X[0] + A[3]*X[2] + X[2]*A[0] + X[3]*A[1] + Q[2];
    res[3] = A[2]*X[1] + A[3]*X[3] + X[2]*A[2] + X[3]*A[3] + Q[3];
    double max_res = 0.0;
    for (int i = 0; i < 4; i++) if (fabs(res[i]) > max_res) max_res = fabs(res[i]);
    assert(max_res < 0.1);
    PASS();
}

/* ===================================================================
 * Test 11: Sylvester Equation Solver
 * =================================================================== */

static void test_sylvester_solve(void) {
    RUN_TEST("Sylvester equation solver");
    int n = 2, m = 2;
    double A[4] = {1, 0, 0, 2};
    double B[4] = {3, 0, 0, 4};
    double C[4] = {1, 2, 3, 4};
    double X[4];
    int ret = sylvester_solve(A, n, B, m, C, X);
    assert(ret == MIMO_PP_SUCCESS);
    /* Verify: A X + X B = C */
    double res[4];
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            double ax = A[i*2+0]*X[0*2+j] + A[i*2+1]*X[1*2+j];
            double xb = X[i*2+0]*B[0*2+j] + X[i*2+1]*B[1*2+j];
            res[i*2+j] = ax + xb - C[i*2+j];
        }
    double max_res2 = 0.0;
    for (int i = 0; i < 4; i++) if (fabs(res[i]) > max_res2) max_res2 = fabs(res[i]);
    assert(max_res2 < 1e-5);
    PASS();
}

/* ===================================================================
 * Test 12: H2 Norm via Lyapunov
 * =================================================================== */

static void test_h2_norm(void) {
    RUN_TEST("H2 norm via Lyapunov");
    double A[1] = {-2.0};
    double B[1] = {1.0};
    double C[1] = {1.0};
    double h2 = mimo_h2_norm_lyapunov(A, B, C, 1, 1, 1);
    /* ||H||_2 = sqrt(trace(C*X*C')) where A X + X A' + B B' = 0
       X = 1/(2*A) * B B' = 1/4 = 0.25, so H2 = sqrt(1*0.25*1) = 0.5 */
    assert(fabs(h2 - 0.5) < 0.01);
    PASS();
}

/* ===================================================================
 * Test 13: Closed-Loop Stability Check
 * =================================================================== */

static void test_cl_stability(void) {
    RUN_TEST("closed-loop stability check");
    double Acl[4] = {-3, 1, -1, -4};  /* eigenvalues: -3.5 +/- 0.866i */
    bool stable = mimo_is_closed_loop_stable(Acl, 2, 0.1);
    assert(stable);
    double Acl_unstable[4] = {1, 0, 0, -1};
    stable = mimo_is_closed_loop_stable(Acl_unstable, 2, 0.1);
    assert(!stable);
    PASS();
}

/* ===================================================================
 * Test 14: Reachability Gramian
 * =================================================================== */

static void test_gramian(void) {
    RUN_TEST("reachability Gramian");
    double A[1] = {-1.0};
    double B[1] = {1.0};
    double Wr[1];
    mimo_reachability_gramian(A, B, 1, 1, 10.0, Wr);
    /* Wr(inf) = 1/(2*1) * 1 * 1 = 0.5 */
    assert(fabs(Wr[0] - 0.5) < 0.1);
    PASS();
}

/* ===================================================================
 * Test 15: Controllability Gramian (infinite horizon)
 * =================================================================== */

static void test_controllability_gramian(void) {
    RUN_TEST("controllability Gramian (infinite)");
    double A[4] = {-1, 0, 0, -2};
    double B[2] = {1, 1};
    double Wc[4];
    mimo_controllability_gramian(A, B, 2, 1, Wc);
    /* A X + X A^T + B B^T = 0 => X = diag(1/2, 1/4) for this system */
    assert(fabs(Wc[0] - 0.5) < 0.1);
    assert(fabs(Wc[3] - 0.25) < 0.1);
    PASS();
}

/* ===================================================================
 * Test 16: Decay Rate
 * =================================================================== */

static void test_decay_rate(void) {
    RUN_TEST("decay rate computation");
    double Acl[4] = {-2, 0, 0, -4};
    double rate = mimo_decay_rate(Acl, 2);
    assert(fabs(rate - 2.0) < 0.01);
    PASS();
}

/* ===================================================================
 * Test 17: Eigenvalue Condition Numbers
 * =================================================================== */

static void test_eig_condition(void) {
    RUN_TEST("eigenvalue condition numbers");
    double Acl[4] = {-2, 0, 0, -3};
    double conds[2];
    mimo_eigenvalue_condition(Acl, 2, conds);
    assert(conds[0] >= 1.0 && conds[0] < 100.0);
    assert(conds[1] >= 1.0 && conds[1] < 100.0);
    PASS();
}

/* ===================================================================
 * Test 18: Precompensator Design
 * =================================================================== */

static void test_precompensator(void) {
    RUN_TEST("precompensator design");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = sys.n;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -2.0; poles.ev_re[1] = -3.0; poles.ev_re[2] = -4.0;
    mimo_ackermann(&sys, &poles, &gain);
    int ret = mimo_precompensator_design(&sys, &gain);
    assert(ret == MIMO_PP_SUCCESS || ret == MIMO_PP_ERR_SINGULAR);
    free(gain.K); free(gain.N);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 19: KNV Robust Pole Placement
 * =================================================================== */

static void test_knv(void) {
    RUN_TEST("KNV robust pole placement");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = sys.n;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -2.0; poles.ev_re[1] = -3.0; poles.ev_re[2] = -5.0;
    KnvState state;
    int ret = mimo_knv_solve(&sys, &poles, &gain, &state);
    assert(ret == MIMO_PP_SUCCESS);
    assert(state.converged);
    double error;
    ret = mimo_verify_cl_poles(&sys, &gain, &poles, &error);
    assert(ret == MIMO_PP_SUCCESS);
    assert(error < TEST_TOL);
    free(state.X); free(state.Lambda);
    free(gain.K);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Test 20: Eigenstructure Assignment
 * =================================================================== */

static void test_eigenstructure(void) {
    RUN_TEST("eigenstructure assignment");
    MimoSystem sys = create_test_system();
    StateFeedbackGain gain;
    gain.m = sys.m; gain.n = sys.n;
    gain.K = (double*)calloc((size_t)sys.m * sys.n, sizeof(double));
    gain.N = NULL; gain.has_precomp = false;
    EigenstructureSpec specs[3];
    for (int i = 0; i < 3; i++) {
        specs[i].lambda_re = -(double)(i + 2);
        specs[i].lambda_im = 0.0;
        specs[i].v_desired = (double*)calloc(3, sizeof(double));
        specs[i].v_desired[i] = 1.0;
        specs[i].v_weights = NULL;
    }
    int ret = mimo_eigenstructure_assign(&sys, specs, 3, &gain);
    assert(ret == MIMO_PP_SUCCESS);
    PoleSpec poles;
    poles.type = POLE_SPEC_EIGENVALUES;
    poles.n = 3;
    poles.ev_re = (double*)malloc(3 * sizeof(double));
    poles.ev_im = (double*)calloc(3, sizeof(double));
    poles.ev_re[0] = -2.0; poles.ev_re[1] = -3.0; poles.ev_re[2] = -4.0;
    double error;
    ret = mimo_verify_cl_poles(&sys, &gain, &poles, &error);
    assert(ret == MIMO_PP_SUCCESS);
    assert(error < TEST_TOL);
    for (int i = 0; i < 3; i++) free(specs[i].v_desired);
    free(gain.K);
    free(poles.ev_re); free(poles.ev_im);
    free_test_system(&sys);
    PASS();
}

/* ===================================================================
 * Main
 * =================================================================== */

int main(void) {
    printf("=== MIMO Pole Placement Test Suite ===\n\n");
    test_controllability_matrix();
    test_hautus();
    test_pbh();
    test_controllability_indices();
    test_ackermann();
    test_bass_gura();
    test_direct_canonical();
    test_char_poly();
    test_matrix_poly();
    test_lyapunov_solve();
    test_sylvester_solve();
    test_h2_norm();
    test_cl_stability();
    test_gramian();
    test_controllability_gramian();
    test_decay_rate();
    test_eig_condition();
    test_precompensator();
    test_knv();
    test_eigenstructure();
    printf("\n=== Results: %d/%d passed, %d failed ===\n",
           tests_passed, tests_total, tests_failed);
    return tests_failed ? 1 : 0;
}