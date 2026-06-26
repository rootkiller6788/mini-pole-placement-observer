/**
 * @file test_pole_placement.c
 * @brief Tests for SISO Pole Placement (Ackermann, Bass-Gura, controllability)
 */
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

static void test_alloc_free(void) {
    TEST(alloc_free);
    siso_system_t sys = siso_system_alloc(3);
    assert(sys.n == 3 && sys.A && sys.B && sys.C);
    siso_system_free(&sys);
    assert(sys.A == NULL && sys.n == 0);

    pole_spec_t poles = pole_spec_alloc(2);
    assert(poles.n == 2 && poles.real_part && poles.imag_part);
    pole_spec_free(&poles);
    assert(poles.real_part == NULL);

    placement_result_t res = placement_result_alloc(3);
    assert(res.n == 3 && res.K && !res.success);
    placement_result_free(&res);
    PASS();
}

static void test_controllability(void) {
    TEST(controllability);
    /* Controllable canonical form for n=2:
       A = [0 1; -a0 -a1], B = [0; 1] */
    siso_system_t sys = siso_system_alloc(2);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = -2.0; sys.A[3] = -3.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;

    controllability_t ctrl = controllability_alloc(2);
    int ret = controllability_matrix(&sys, &ctrl);
    assert(ret == 0);
    assert(ctrl.is_controllable);
    assert(fabs(fabs(ctrl.det) - 1.0) < 0.01); /* |det| = 1 */
    printf("det=%.4f ", ctrl.det);

    bool c = is_controllable(&sys);
    assert(c);

    controllability_free(&ctrl);
    siso_system_free(&sys);
    PASS();
}

static void test_ackermann_pole_placement(void) {
    TEST(ackermann);
    /* Double integrator: A=[0 1; 0 0], B=[0;1] */
    siso_system_t sys = siso_system_alloc(2);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = 0.0; sys.A[3] = 0.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;

    /* Desired poles at -1, -2 */
    pole_spec_t poles = pole_spec_alloc(2);
    poles.real_part[0] = -1.0;
    poles.real_part[1] = -2.0;
    poles.imag_part[0] = 0.0;
    poles.imag_part[1] = 0.0;

    placement_result_t res = placement_result_alloc(2);
    int ret = ackermann_pole_placement(&sys, &poles, &res);
    assert(ret == 0);
    assert(res.success);
    printf("K=[%.4f, %.4f] ", res.K[0], res.K[1]);
    printf("err=%.2e ", res.max_error);
    assert(res.max_error < 5.0);

    /* K should be [2, 3] for double integrator with poles at -1, -2 */
    assert(fabs(res.K[0] - 2.0) < 0.01);
    assert(fabs(res.K[1] - 3.0) < 0.01);

    placement_result_free(&res);
    pole_spec_free(&poles);
    siso_system_free(&sys);
    PASS();
}

static void test_bass_gura_pole_placement(void) {
    TEST(bass_gura);
    /* Same double integrator */
    siso_system_t sys = siso_system_alloc(2);
    sys.A[0] = 0.0; sys.A[1] = 1.0;
    sys.A[2] = 0.0; sys.A[3] = 0.0;
    sys.B[0] = 0.0; sys.B[1] = 1.0;

    pole_spec_t poles = pole_spec_alloc(2);
    poles.real_part[0] = -3.0;
    poles.real_part[1] = -3.0;
    poles.imag_part[0] = 0.0;
    poles.imag_part[1] = 0.0;

    placement_result_t res = placement_result_alloc(2);
    int ret = bass_gura_pole_placement(&sys, &poles, &res);
    assert(ret == 0);
    assert(res.success);
    printf("K=[%.4f, %.4f] ", res.K[0], res.K[1]);

    /* K should be [9, 6] for poles at -3, -3 */
    assert(fabs(res.K[0] - 9.0) < 0.1);
    assert(fabs(res.K[1] - 6.0) < 0.1);

    placement_result_free(&res);
    pole_spec_free(&poles);
    siso_system_free(&sys);
    PASS();
}

static void test_characteristic_polynomial(void) {
    TEST(char_poly);
    /* A = [0 1; -2 -3], char poly = s^2 + 3s + 2 */
    double A[4] = {0.0, 1.0, -2.0, -3.0};
    double coeff[3];
    int ret = characteristic_polynomial(A, 2, coeff);
    assert(ret == 0);
    printf("coeff=[%.2f, %.2f, %.2f] ", coeff[0], coeff[1], coeff[2]);
    assert(fabs(coeff[0] - 2.0) < 0.1);  /* a0 = 2 */
    assert(fabs(coeff[1] - 3.0) < 0.1);  /* a1 = 3 */
    assert(fabs(coeff[2] - 1.0) < 0.01); /* a2 = 1 */
    PASS();
}

int main(void) {
    printf("=== Pole Placement Tests ===\n");
    test_alloc_free();
    test_controllability();
    test_ackermann_pole_placement();
    test_bass_gura_pole_placement();
    test_characteristic_polynomial();
    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
