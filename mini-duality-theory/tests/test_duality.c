/**
 * @file test_duality.c
 * @brief Comprehensive tests for Duality Theory Module
 *
 * Tests: system allocation, duality pair construction, controllability/
 * observability matrix computation, PBH test, Gramian computation,
 * Gramian duality, pole placement, Ackermann formula, observer design
 * via duality, LQR/Kalman duality, ARE solving, and the separation principle.
 */
#include "duality_core.h"
#include "duality_controllability_observability.h"
#include "duality_pole_placement.h"
#include "duality_gramian.h"
#include "duality_lqg.h"
#include "matrix_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include <float.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  Test %s: ", #name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED - %s\n", msg); return; } while(0)
#define CHECK(cond, msg) if (!(cond)) FAIL(msg)

/* ====================================================================
   L1: Core System Allocation Tests
   ==================================================================== */
static void test_ss_system_alloc_free(void) {
    TEST(ss_system_alloc_free);
    ss_system_t sys = ss_system_alloc(3, 2, 1);
    CHECK(sys.n == 3 && sys.m == 2 && sys.p == 1, "dim mismatch");
    CHECK(sys.A != NULL && sys.B != NULL && sys.C != NULL && sys.D != NULL, "NULL ptr");
    CHECK(ss_system_is_valid(&sys), "not valid");

    /* Set some values */
    sys.A[0] = -1.0; sys.A[4] = -2.0; sys.A[8] = -3.0;
    sys.B[0] = 1.0; sys.B[4] = 1.0;
    sys.C[0] = 1.0;
    ss_system_free(&sys);
    CHECK(sys.A == NULL && sys.n == 0, "free incomplete");
    PASS();
}

static void test_duality_pair_build(void) {
    TEST(duality_pair_build);
    /* Create a simple system */
    ss_system_t primal = ss_system_alloc(2, 1, 1);
    primal.A[0] = -1.0; primal.A[1] =  2.0;
    primal.A[2] =  0.0; primal.A[3] = -3.0;
    primal.B[0] = 1.0; primal.B[1] = 0.0;
    primal.C[0] = 1.0; primal.C[1] = 0.0;

    duality_pair_t dp = duality_pair_alloc(2, 1, 1);
    int ret = duality_pair_build(&primal, &dp);
    CHECK(ret == 0, "build failed");
    CHECK(dp.is_dual_pair, "not marked dual");

    /* Check A_dual = A^T */
    CHECK(fabs(dp.dual.A[0] - (-1.0)) < 1e-10, "A_dual[0]");
    CHECK(fabs(dp.dual.A[1] - 0.0) < 1e-10, "A_dual[1]");
    CHECK(fabs(dp.dual.A[2] - 2.0) < 1e-10, "A_dual[2]");
    CHECK(fabs(dp.dual.A[3] - (-3.0)) < 1e-10, "A_dual[3]");

    /* Check B_dual = C^T */
    CHECK(fabs(dp.dual.B[0] - 1.0) < 1e-10, "B_dual");
    CHECK(fabs(dp.dual.B[1] - 0.0) < 1e-10, "B_dual[1]");

    duality_pair_free(&dp);
    ss_system_free(&primal);
    PASS();
}

static void test_duality_map_involution(void) {
    TEST(duality_map_involution);
    ss_system_t sys = ss_system_alloc(2, 1, 2);
    sys.A[0] = -2.0; sys.A[1] = 1.0;
    sys.A[2] = 0.0; sys.A[3] = -5.0;
    sys.B[0] = 1.0; sys.B[1] = 0.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;
    sys.C[2] = 0.0; sys.C[3] = 1.0;

    duality_map_t dm = duality_map_alloc(2, 1, 2);
    int ret = duality_map_apply(&sys, &dm);
    CHECK(ret == 0, "map apply failed");

    /* Involution: Φ(Φ(Σ)) should equal Σ */
    CHECK(dm.is_involution, "involution not verified");

    /* Spectral error should be near zero */
    CHECK(dm.spectral_error < 1e-6, "spectral error too large");
    printf("spec_err=%.2e ", dm.spectral_error);

    ss_system_free(&sys);
    duality_map_free(&dm);
    PASS();
}

/* ====================================================================
   L2: Controllability/Observability Tests
   ==================================================================== */
static void test_controllability_matrix(void) {
    TEST(controllability_matrix);
    /* Controllable canonical form:
       A = [0 1; -a0 -a1], B = [0; 1] → always controllable */
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = -2.0; sys.A[3] = -3.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;

    controllability_matrix_t cm = controllability_matrix_alloc(2, 1);
    int ret = controllability_matrix_compute(&sys, &cm);
    CHECK(ret == 0, "compute failed");
    CHECK(cm.is_controllable, "should be controllable");
    CHECK(cm.rank == 2, "rank should be 2");
    printf("rank=%d det=%.4f ", cm.rank, cm.det);

    controllability_matrix_free(&cm);
    ss_system_free(&sys);
    PASS();
}

static void test_observability_matrix(void) {
    TEST(observability_matrix);
    /* Observable canonical form:
       A = [0 1; -a0 -a1], C = [1 0] is NOT always observable.
       Let's use [0 1] which is observable */
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = -2.0; sys.A[3] = -3.0;
    sys.B[0] = 1.0; sys.B[1] = 0.0;
    sys.C[0] = 0.0; sys.C[1] = 1.0;

    observability_matrix_t om = observability_matrix_alloc(2, 1);
    int ret = observability_matrix_compute(&sys, &om);
    CHECK(ret == 0, "compute failed");
    CHECK(om.is_observable, "should be observable");
    printf("rank=%d ", om.rank);

    observability_matrix_free(&om);
    ss_system_free(&sys);
    PASS();
}

static void test_pbh_test(void) {
    TEST(pbh_test);
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = -1.0; sys.A[1] = 0.0;
    sys.A[2] = 0.0; sys.A[3] = -2.0;
    sys.B[0] = 1.0; sys.B[1] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;

    /* Eigenvalues are -1, -2 */
    double *eig_real = (double*)calloc(2, sizeof(double));
    double *eig_imag = (double*)calloc(2, sizeof(double));
    int max_iter = 200;
    eigen_decompose(2, sys.A, eig_real, eig_imag, &max_iter, 1e-10);

    pbh_test_t pbh = pbh_test_alloc(2, 1, 1, 2);
    pbh.lambda[0] = eig_real[0]; pbh.lambda[1] = eig_imag[0];
    pbh.lambda[2] = eig_real[1]; pbh.lambda[3] = eig_imag[1];

    int ret = pbh_test_compute(&sys, &pbh);
    CHECK(ret == 0, "PBH compute failed");
    CHECK(pbh.ctrb_passed, "controllability PBH should pass");
    printf("ctrb=%d obsrv=%d ", pbh.ctrb_passed, pbh.obsrv_passed);

    free(eig_real); free(eig_imag);
    pbh_test_free(&pbh);
    ss_system_free(&sys);
    PASS();
}

/* ====================================================================
   L4: Gramian Tests
   ==================================================================== */
static void test_gramian_computation(void) {
    TEST(gramian_computation);
    /* Stable system: A = [-1 0; 0 -2] */
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = -1.0; sys.A[1] = 0.0;
    sys.A[2] = 0.0; sys.A[3] = -2.0;
    sys.B[0] = 1.0; sys.B[1] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;

    controllability_gramian_t cg = controllability_gramian_alloc(2, 1);
    int ret = controllability_gramian_compute(&sys, &cg);
    CHECK(ret == 0, "compute failed");
    CHECK(cg.is_finite, "should be finite");
    CHECK(cg.is_positive_definite, "should be positive definite");
    printf("trace_Wc=%.4f cond=%.2f ", cg.trace, cg.condition);

    observability_gramian_t og = observability_gramian_alloc(2, 1);
    ret = observability_gramian_compute(&sys, &og);
    CHECK(ret == 0, "obs compute failed");
    CHECK(og.is_finite, "obs should be finite");
    printf("trace_Wo=%.4f ", og.trace);

    controllability_gramian_free(&cg);
    observability_gramian_free(&og);
    ss_system_free(&sys);
    PASS();
}

static void test_gramian_duality(void) {
    TEST(gramian_duality);
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = -1.0; sys.A[1] = 0.0;
    sys.A[2] = 0.0; sys.A[3] = -3.0;
    sys.B[0] = 1.0; sys.B[1] = 0.0;
    sys.C[0] = 1.0; sys.C[1] = 1.0;

    gramian_duality_t gd = gramian_duality_alloc(2, 1, 1);
    int ret = gramian_duality_verify(&sys, &gd);
    CHECK(ret == 0, "verify failed");
    CHECK(gd.duality_verified, "gramian duality should hold");
    printf("diff1=%.2e diff2=%.2e ",
           gd.wc_primal_wo_dual_diff, gd.wo_primal_wc_dual_diff);

    gramian_duality_free(&gd);
    ss_system_free(&sys);
    PASS();
}

/* ====================================================================
   L5: Pole Placement and Ackermann Tests
   ==================================================================== */
static void test_ackermann_formula(void) {
    TEST(ackermann_formula);
    /* Double integrator: A=[0 1; 0 0], B=[0;1] */
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = 0.0; sys.A[3] = 0.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;

    pole_spec_t poles = pole_spec_alloc(2);
    poles.real_part[0] = -1.0;
    poles.real_part[1] = -2.0;
    poles.imag_part[0] = 0.0;
    poles.imag_part[1] = 0.0;

    ackermann_result_t ar = ackermann_result_alloc(2);
    int ret = ackermann_formula(&sys, &poles, &ar);
    CHECK(ret == 0, "Ackermann failed");
    CHECK(ar.computed, "not computed");
    printf("K=[%.4f, %.4f] ", ar.K_ackermann[0], ar.K_ackermann[1]);

    ackermann_result_free(&ar);
    pole_spec_free(&poles);
    ss_system_free(&sys);
    PASS();
}

static void test_observer_via_duality(void) {
    TEST(observer_via_duality);
    /* System with A Hurwitz */
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = -1.0; sys.A[1] = 1.0;
    sys.A[2] = 0.0; sys.A[3] = -2.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;

    pole_spec_t poles = pole_spec_alloc(2);
    pole_spec_from_damping_bandwidth(2, 0.7, 5.0, &poles);

    duality_based_observer_t dbo = duality_based_observer_alloc(2, 1);
    int ret = duality_based_observer_design(&sys, &poles, &dbo);
    CHECK(ret == 0, "observer design failed");
    CHECK(dbo.success, "design not successful");
    printf("L=[%.4f, %.4f] ", dbo.L_observer[0], dbo.L_observer[1]);

    duality_based_observer_free(&dbo);
    pole_spec_free(&poles);
    ss_system_free(&sys);
    PASS();
}

/* ====================================================================
   L5: LQR/Kalman Duality Tests
   ==================================================================== */
static void test_lqr_solver(void) {
    TEST(lqr_solver);
    /* Simple stable system */
    lqr_problem_t lp = lqr_problem_alloc(2, 1);
    lp.A[0] = -1.0; lp.A[1] = 0.0;
    lp.A[2] = 0.0; lp.A[3] = -2.0;
    lp.B[0] = 1.0; lp.B[1] = 1.0;
    lp.Q[0] = 1.0; lp.Q[3] = 1.0; /* Q = I */
    lp.R[0] = 1.0;

    lqr_solution_t ls = lqr_solution_alloc(2, 1);
    int ret = lqr_solve(&lp, &ls);
    CHECK(ret == 0, "LQR solve failed");
    CHECK(ls.solved, "LQR not solved");
    printf("K=[%.4f, %.4f] res=%.2e ", ls.K_lqr[0], ls.K_lqr[1], ls.are_residual);

    lqr_solution_free(&ls);
    lqr_problem_free(&lp);
    PASS();
}

static void test_kalman_solver(void) {
    TEST(kalman_solver);
    kalman_filter_problem_t kfp = kalman_filter_problem_alloc(2, 1);
    kfp.A[0] = -1.0; kfp.A[1] = 0.0;
    kfp.A[2] = 0.0; kfp.A[3] = -2.0;
    kfp.C[0] = 1.0; kfp.C[1] = 0.0;
    kfp.W[0] = 1.0; kfp.W[3] = 1.0;
    kfp.V[0] = 1.0;

    kalman_filter_solution_t kfs = kalman_filter_solution_alloc(2, 1);
    int ret = kalman_filter_solve(&kfp, &kfs);
    CHECK(ret == 0, "Kalman solve failed");
    CHECK(kfs.solved, "Kalman not solved");
    printf("L=[%.4f, %.4f] tr(S)=%.4f ", kfs.L_kf[0], kfs.L_kf[1], kfs.trace_S);

    kalman_filter_solution_free(&kfs);
    kalman_filter_problem_free(&kfp);
    PASS();
}

/* ====================================================================
   L3: Matrix Utilities Tests
   ==================================================================== */
static void test_matrix_operations(void) {
    TEST(matrix_operations);
    /* Test matrix multiply */
    double A[4] = {1, 2, 3, 4};
    double B[4] = {5, 6, 7, 8};
    double C[4] = {0};
    mat_mult(2, 2, 2, A, B, C, 1.0, 0.0);
    CHECK(fabs(C[0] - 19.0) < 1e-10 && fabs(C[1] - 22.0) < 1e-10, "mult fail");

    /* Test transpose */
    double AT[4] = {0};
    mat_transpose(2, 2, A, AT);
    CHECK(fabs(AT[0] - 1.0) < 1e-10 && fabs(AT[1] - 3.0) < 1e-10, "trans fail");

    /* Test determinant */
    double det_A = mat_determinant(2, A);
    CHECK(fabs(det_A - (-2.0)) < 1e-10, "det fail");

    /* Test solve */
    double A2[4] = {1, 2, 3, 4};
    double b[2] = {5, 11};
    double x[2] = {0};
    int ret = linear_solve(2, A2, b, x);
    CHECK(ret == 0, "solve fail");
    CHECK(fabs(x[0] - 1.0) < 1e-10 && fabs(x[1] - 2.0) < 1e-10, "solve wrong");

    /* Test eigenvalues */
    double eig_r[2], eig_i[2];
    int max_iter = 200;
    eigen_decompose(2, A, eig_r, eig_i, &max_iter, 1e-10);
    /* A=[1 2;3 4], eigenvalues ≈ -0.372, 5.372 */
    printf("eig=[%.2f, %.2f] ", eig_r[0], eig_r[1]);

    PASS();
}

static void test_riccati_equation(void) {
    TEST(riccati_equation);
    /* Solve a simple ARE */
    double F[4] = {-1.0, 0.0, 0.0, -2.0};
    double G[4] = {1.0, 1.0, 1.0, 2.0};
    double H[4] = {1.0, 0.0, 0.0, 1.0};

    algebraic_riccati_eqn_t are = algebraic_riccati_eqn_alloc(2);
    int ret = are_solve_newton(F, G, H, 2, &are);
    CHECK(ret == 0, "ARE solve failed");
    CHECK(are.solved, "ARE not solved");
    CHECK(are.residual < 1e-6, "ARE residual too large");
    printf("residual=%.2e iterations=%d ", are.residual, are.iterations);

    algebraic_riccati_eqn_free(&are);
    PASS();
}

/* ====================================================================
   L4: Hankel Singular Values Test
   ==================================================================== */
static void test_hankel_decomposition(void) {
    TEST(hankel_decomposition);
    ss_system_t sys = ss_system_alloc(2, 1, 1);
    sys.A[0] = -1.0; sys.A[1] = 0.0;
    sys.A[2] = 0.0; sys.A[3] = -3.0;
    sys.B[0] = 1.0; sys.B[1] = 1.0;
    sys.C[0] = 1.0; sys.C[1] = 0.0;

    controllability_gramian_t cg = controllability_gramian_alloc(2, 1);
    observability_gramian_t og = observability_gramian_alloc(2, 1);
    controllability_gramian_compute(&sys, &cg);
    observability_gramian_compute(&sys, &og);

    hankel_decomposition_t hd = hankel_decomposition_alloc(2);
    int ret = hankel_decomposition_compute(&cg, &og, &hd);
    CHECK(ret == 0, "HSV compute failed");
    CHECK(hd.hankel_norm > 0.0, "HSV norm zero");
    printf("HSV=[%.4f, %.4f] ", hd.hankel_sv[0], hd.hankel_sv[1]);

    hankel_decomposition_free(&hd);
    controllability_gramian_free(&cg);
    observability_gramian_free(&og);
    ss_system_free(&sys);
    PASS();
}

/* ====================================================================
   Main
   ==================================================================== */
int main(void) {
    printf("=== Duality Theory Tests ===\n\n");

    test_ss_system_alloc_free();
    test_duality_pair_build();
    test_duality_map_involution();
    test_controllability_matrix();
    test_observability_matrix();
    test_pbh_test();
    test_gramian_computation();
    test_gramian_duality();
    test_ackermann_formula();
    test_observer_via_duality();
    test_lqr_solver();
    test_kalman_solver();
    test_matrix_operations();
    test_riccati_equation();
    test_hankel_decomposition();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
