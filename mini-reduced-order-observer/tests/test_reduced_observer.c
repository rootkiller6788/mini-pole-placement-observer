/**
 * @file test_reduced_observer.c
 * @brief Test suite for reduced-order observer core functionality
 * @module mini-reduced-order-observer
 *
 * Tests: observer creation, continuous/discrete update, state reconstruction,
 * error convergence, separation principle verification.
 */

#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define ASSERT(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define ASSERT_NEAR(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { \
    printf("FAIL: %s (%.6f vs %.6f)\n", msg, a, b); tests_failed++; return; } } while(0)

static void test_observer_create_dc_motor(void) {
    TEST("dc_motor_create");
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_BUTTERWORTH,
        .ts = 0.5,
        .damping = 0.707,
        .alpha = 8.0,
        .dt = 0.001,
        .discrete = false
    };
    ReducedObserver *obs = ro_observer_dc_motor_create(1.0, 0.5, 0.1, 0.01, 0.001, &config);
    ASSERT(obs != NULL, "DC motor observer NULL");
    ASSERT(obs->n == 2, "n should be 2");
    ASSERT(obs->n_minus_p == 1, "reduced order should be 1");
    ASSERT(obs->is_initialized, "observer not initialized");

    ro_observer_print(obs);
    ro_observer_free(obs);
    PASS();
}

static void test_observer_create_msd(void) {
    TEST("msd_create");
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_ITAE,
        .ts = 0.3,
        .damping = 0.8,
        .alpha = 13.3,
        .dt = 0.001,
        .discrete = false
    };
    ReducedObserver *obs = ro_observer_msd_create(1.0, 0.5, 10.0, &config);
    ASSERT(obs != NULL, "MSD observer NULL");
    ASSERT(obs->n == 2, "n should be 2");
    ASSERT(obs->n_minus_p == 1, "reduced order should be 1");
    ASSERT(obs->L != NULL, "gain L NULL");
    ASSERT(obs->F != NULL, "dynamics F NULL");

    ro_observer_free(obs);
    PASS();
}

static void test_observer_create_aircraft(void) {
    TEST("aircraft_pitch_create");
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_LQR_OPTIMAL,
        .ts = 0.2,
        .damping = 0.8,
        .Q_ratio = 10.0,
        .alpha = 20.0,
        .dt = 0.001,
        .discrete = false
    };
    /* Typical short-period: Z_α=-1.5, Z_q=0.98, M_α=12, M_q=-2, M_δ=-20 */
    ReducedObserver *obs = ro_observer_aircraft_pitch_create(-1.5, 0.98, 12.0, -2.0, -20.0, &config);
    ASSERT(obs != NULL, "Aircraft observer NULL");
    ASSERT(obs->n == 2, "n should be 2");

    ro_observer_free(obs);
    PASS();
}

static void test_observer_continuous_update(void) {
    TEST("continuous_update");
    ReducedObserverConfig config = {
        .method = OBSERVER_DESIGN_BUTTERWORTH,
        .ts = 0.5,
        .alpha = 8.0,
        .damping = 0.707,
        .dt = 0.001,
        .discrete = false
    };
    ReducedObserver *obs = ro_observer_msd_create(1.0, 0.5, 10.0, &config);
    ASSERT(obs != NULL, "create failed");

    /* Simulate: real position oscillates, observer tracks velocity */
    RO_Vector *u = ro_vector_create_from_array((double[]){0.0}, 1);
    RO_Vector *y = ro_vector_create_from_array((double[]){1.0}, 1);
    RO_Vector *x_hat = NULL;

    /* Run observer for 100 steps */
    for (int i = 0; i < 100; i++) {
        double t = i * 0.001;
        y->data[0] = cos(3.0 * t); /* simulated position measurement */

        bool ok = ro_observer_update_continuous(obs, u, y, 0.001, &x_hat);
        ASSERT(ok, "update failed");
        ASSERT(x_hat != NULL, "x_hat NULL");
        ASSERT(x_hat->size == 2, "x_hat size wrong");

        /* Estimated position should approach measured */
        ASSERT_NEAR(x_hat->data[0], y->data[0], 0.5,
                    "position estimate far from measurement");

        ro_vector_free(x_hat);
        x_hat = NULL;
    }

    ro_vector_free(u);
    ro_vector_free(y);
    ro_observer_free(obs);
    PASS();
}

static void test_error_convergence(void) {
    TEST("error_convergence");
    /* Build a simple system and verify error decays */
    RO_Matrix *A22 = ro_matrix_create_from_array((double[]){-2.0}, 1, 1);
    RO_Matrix *A12 = ro_matrix_create_from_array((double[]){1.0}, 1, 1);
    RO_Matrix *L   = ro_matrix_create_from_array((double[]){3.0}, 1, 1);

    RO_Matrix *LA12 = ro_matrix_mult(L, A12);
    RO_Matrix *A_err = ro_matrix_sub(A22, LA12);
    ro_matrix_free(LA12);

    /* A_err = -2 - 3*1 = -5, should be stable */
    ASSERT(ro_is_hurwitz(A_err), "A_err should be Hurwitz");

    double conv_rate = ro_error_convergence_rate(A_err);
    ASSERT_NEAR(conv_rate, 5.0, 0.01, "convergence rate should be 5");

    double ts5, ts2;
    ro_error_settling_time(A_err, &ts5, &ts2);
    ASSERT_NEAR(ts5, 3.0/5.0, 0.01, "5% settling time wrong");
    ASSERT_NEAR(ts2, 4.0/5.0, 0.01, "2% settling time wrong");

    ro_matrix_free(A22); ro_matrix_free(A12); ro_matrix_free(L);
    ro_matrix_free(A_err);
    PASS();
}

static void test_lyapunov_stability(void) {
    TEST("lyapunov_stability");
    RO_Matrix *A = ro_matrix_create_from_array((double[]){-3.0, 1.0, 0.0, -2.0}, 2, 2);
    RO_Matrix *I = ro_matrix_create_identity(2);

    RO_Matrix *P = ro_lyapunov_solve(A, I);
    ASSERT(P != NULL, "Lyapunov solution NULL");

    /* P should be positive definite: check diagonal elements > 0 */
    ASSERT(P->data[0] > 0, "P[0,0] not positive");
    ASSERT(P->data[3] > 0, "P[1,1] not positive");

    /* Check Lyapunov equation: A'P + PA = -I */
    /* Verify diagonal: 2 * (p11*a11 + p12*a21) for first element? */
    /* For this test just verify P is well-defined */
    RO_Vector *e = ro_vector_create_from_array((double[]){1.0, 0.5}, 2);
    double V = ro_lyapunov_value(P, e);
    ASSERT(V > 0, "Lyapunov value should be positive");

    double dV = ro_lyapunov_derivative(A, P, e);
    ASSERT(dV < 0, "Lyapunov derivative should be negative");

    ro_matrix_free(A); ro_matrix_free(I); ro_matrix_free(P);
    ro_vector_free(e);
    PASS();
}

static void test_separation_principle(void) {
    TEST("separation_principle");
    /* Simple 2nd-order system */
    RO_Matrix *A = ro_matrix_create_from_array((double[]){0, 1, -2, -3}, 2, 2);
    RO_Matrix *B = ro_matrix_create_from_array((double[]){0, 1}, 2, 1);
    RO_Matrix *K = ro_matrix_create_from_array((double[]){1.0, 2.0}, 1, 2);
    RO_Matrix *A_err = ro_matrix_create_from_array((double[]){-5.0}, 1, 1);

    bool ok = ro_verify_separation_principle(A, B, K, A_err, 0.01);
    ASSERT(ok, "Separation principle should hold");

    RO_Matrix *A_aug = NULL;
    ok = ro_build_augmented_system(A, B, K, A_err, &A_aug);
    ASSERT(ok, "augmented system build failed");
    ASSERT(A_aug != NULL, "augmented system NULL");
    ASSERT(A_aug->rows == 3, "augmented system size wrong");
    ASSERT(A_aug->cols == 3, "augmented system cols wrong");

    ro_matrix_free(A); ro_matrix_free(B); ro_matrix_free(K);
    ro_matrix_free(A_err); ro_matrix_free(A_aug);
    PASS();
}

static void test_innovation_whiteness(void) {
    TEST("innovation_whiteness");
    /* Create vectors with zero-mean random-like data */
    int N = 10;
    RO_Vector **innovs = (RO_Vector**)malloc((size_t)N * sizeof(RO_Vector*));
    for (int i = 0; i < N; i++) {
        innovs[i] = ro_vector_create_from_array((double[]){sin(i*0.5)*0.1}, 1);
    }
    double corr = ro_innovation_whiteness_test((const RO_Vector**)innovs, N, 1);
    /* Correlation should be bounded */
    ASSERT(fabs(corr) < 0.1, "innovation should be nearly white");
    for (int i = 0; i < N; i++) ro_vector_free(innovs[i]);
    free(innovs);
    PASS();
}

static void test_complexity_ratio(void) {
    TEST("complexity_ratio");
    double ratio = ro_observer_complexity_ratio(4, 2);
    /* Full-order: O(16), Reduced: O(4), ratio = 4 */
    ASSERT_NEAR(ratio, 4.0, 0.01, "complexity ratio for n=4,p=2 should be 4");

    ratio = ro_observer_complexity_ratio(6, 1);
    ASSERT_NEAR(ratio, 36.0/25.0, 0.01, "complexity ratio for n=6,p=1 wrong");
    PASS();
}

static void test_hurwitz_detection(void) {
    TEST("hurwitz_detection");
    /* Hurwitz */
    RO_Matrix *A1 = ro_matrix_create_from_array((double[]){-1, 2, -2, -3}, 2, 2);
    ASSERT(ro_is_hurwitz(A1), "should be Hurwitz");
    ASSERT(ro_stability_margin(A1) > 0, "stability margin should be positive");

    /* Not Hurwitz */
    RO_Matrix *A2 = ro_matrix_create_from_array((double[]){1, 0, 0, -1}, 2, 2);
    ASSERT(!ro_is_hurwitz(A2), "should not be Hurwitz");

    ro_matrix_free(A1); ro_matrix_free(A2);
    PASS();
}

static void test_observability(void) {
    TEST("observability_tests");
    RO_Matrix *A = ro_matrix_create_from_array((double[]){0, 1, -2, -3}, 2, 2);
    RO_Matrix *C = ro_matrix_create_from_array((double[]){1, 0}, 1, 2);

    ASSERT(ro_is_observable(A, C), "should be observable");
    ASSERT(ro_is_detectable(A, C), "should be detectable");
    ASSERT(ro_pbh_observability_test(A, C), "should pass PBH test");

    int obs_idx = ro_observability_index(A, C);
    ASSERT(obs_idx > 0, "observability index should be positive");

    RO_Matrix *Wo = ro_observability_gramian(A, C);
    /* Wo might be NULL if A is not Hurwitz */
    if (Wo) {
        ASSERT(Wo->rows == 2, "Gramian size wrong");
        ro_matrix_free(Wo);
    }

    ro_matrix_free(A); ro_matrix_free(C);
    PASS();
}

static void test_butterworth_poles(void) {
    TEST("butterworth_poles");
    int n = 3;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    ro_butterworth_poles(n, 10.0, real, imag);

    /* Check all poles have negative real parts */
    for (int i = 0; i < n; i++) {
        ASSERT(real[i] < 0, "Butterworth pole not in LHP");
    }
    /* Check magnitude approximately 10 */
    for (int i = 0; i < n; i++) {
        double mag = sqrt(real[i]*real[i] + imag[i]*imag[i]);
        ASSERT_NEAR(mag, 10.0, 0.1, "pole magnitude not ω_c");
    }
    free(real); free(imag);
    PASS();
}

static void test_itae_poles(void) {
    TEST("itae_poles");
    int n = 3;
    double *real = (double*)malloc((size_t)n * sizeof(double));
    double *imag = (double*)malloc((size_t)n * sizeof(double));
    ro_itae_poles(n, 5.0, real, imag);

    for (int i = 0; i < n; i++) {
        ASSERT(real[i] < 0, "ITAE pole not in LHP");
    }
    free(real); free(imag);
    PASS();
}

static void test_performance_metrics(void) {
    TEST("performance_metrics");
    /* Simulated error decay: e(t) = exp(-5t) */
    int N = 100;
    double dt = 0.01;
    double *norms = (double*)malloc((size_t)N * sizeof(double));
    double *times = (double*)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        times[i] = i * dt;
        norms[i] = exp(-5.0 * times[i]);
    }

    ObserverPerformance *perf = ro_compute_performance(norms, times, N, dt);
    ASSERT(perf != NULL, "performance NULL");
    ASSERT_NEAR(perf->settling_time_5, 3.0/5.0, 0.1, "settling time wrong");
    ASSERT(perf->steady_state_error < 1e-2, "steady state error too large");

    ro_performance_print(perf);
    ro_performance_free(perf);
    free(norms); free(times);
    PASS();
}

static void test_s_to_z_conversion(void) {
    TEST("s_to_z_poles");
    double s_real[2] = {-2.0, -2.0};
    double s_imag[2] = {0.0, 0.0};
    double z_real[2], z_imag[2];
    ro_s_to_z_poles(s_real, s_imag, 2, 0.1, z_real, z_imag);

    /* For s=-2, dt=0.1: z = (1+sT/2)/(1-sT/2) = (1-0.1)/(1+0.1) = 0.9/1.1 ≈ 0.818 */
    ASSERT_NEAR(z_real[0], 0.9/1.1, 0.001, "z-plane mapping wrong");
    ASSERT(fabs(z_imag[0]) < 1e-10, "imaginary part should be zero");

    /* Round-trip */
    double s2_real[2], s2_imag[2];
    ro_z_to_s_poles(z_real, z_imag, 2, 0.1, s2_real, s2_imag);
    ASSERT_NEAR(s2_real[0], -2.0, 0.01, "round-trip s-plane error");
    PASS();
}

static void test_reconstruct_full_state(void) {
    TEST("reconstruct_full_state");
    /* 3-state system, p=2 (first 2 states measured) */
    RO_Matrix *T_inv = ro_matrix_create_identity(3);
    RO_Vector *y = ro_vector_create_from_array((double[]){1.0, 2.0}, 2);
    RO_Vector *x2_hat = ro_vector_create_from_array((double[]){3.0}, 1);
    RO_Vector *x_hat = NULL;

    bool ok = ro_reconstruct_full_state(T_inv, y, x2_hat, &x_hat);
    ASSERT(ok, "reconstruct failed");
    ASSERT(x_hat != NULL, "x_hat NULL");
    ASSERT(x_hat->size == 3, "size wrong");
    ASSERT_NEAR(x_hat->data[0], 1.0, 1e-10, "x[0] wrong");
    ASSERT_NEAR(x_hat->data[1], 2.0, 1e-10, "x[1] wrong");
    ASSERT_NEAR(x_hat->data[2], 3.0, 1e-10, "x[2] wrong");

    ro_matrix_free(T_inv);
    ro_vector_free(y); ro_vector_free(x2_hat); ro_vector_free(x_hat);
    PASS();
}

static void test_matrix_eigenvalues(void) {
    TEST("matrix_eigenvalues");
    RO_Matrix *A = ro_matrix_create_from_array(
        (double[]){0, 1, -2, -3}, 2, 2);
    double real[2], imag[2];
    int ret = ro_matrix_eigenvalues(A, real, imag);
    ASSERT(ret == 0, "eigenvalue computation failed");

    /* For A = [0 1; -2 -3]: characteristic is λ²+3λ+2 = (λ+1)(λ+2) */
    /* So eigenvalues are -1 and -2 */
    bool found_m1 = false, found_m2 = false;
    for (int i = 0; i < 2; i++) {
        if (fabs(real[i] + 1.0) < 0.1 && fabs(imag[i]) < 0.1) found_m1 = true;
        if (fabs(real[i] + 2.0) < 0.1 && fabs(imag[i]) < 0.1) found_m2 = true;
    }
    ASSERT(found_m1, "eigenvalue -1 not found");
    ASSERT(found_m2, "eigenvalue -2 not found");

    ro_matrix_free(A);
    PASS();
}

int main(void) {
    printf("=== Reduced-Order Observer Tests ===\n\n");

    test_observer_create_dc_motor();
    test_observer_create_msd();
    test_observer_create_aircraft();
    test_observer_continuous_update();
    test_error_convergence();
    test_lyapunov_stability();
    test_separation_principle();
    test_innovation_whiteness();
    test_complexity_ratio();
    test_hurwitz_detection();
    test_observability();
    test_butterworth_poles();
    test_itae_poles();
    test_performance_metrics();
    test_s_to_z_conversion();
    test_reconstruct_full_state();
    test_matrix_eigenvalues();

    printf("\n=== Results: %d/%d passed, %d failed ===\n",
           tests_passed, tests_run, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
