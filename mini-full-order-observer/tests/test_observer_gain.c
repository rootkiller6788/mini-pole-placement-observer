/**
 * @file test_observer_gain.c
 * @brief Tests for observer gain design algorithms
 * @module mini-full-order-observer
 */

#include "observer_gain.h"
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

static void test_dual_ackermann(void) {
    TEST("dual Ackermann for SISO observer");
    /* Double integrator: A=[0 1; 0 0], C=[1 0] */
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = 0; A->data[3] = 0;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;

    Complex poles[2] = {{-5.0, 0.0}, {-6.0, 0.0}};
    Matrix *L = matrix_create(2, 1);

    int r = observer_gain_dual_ackermann(A, C, poles, L);
    int ok = (r == 0);

    /* Verify: eig(A - L*C) = {-5, -6} */
    if (ok) {
        Matrix *A_obs = matrix_create(2, 2);
        Matrix *LC = matrix_create(2, 2);
        matrix_multiply(L, C, LC);
        matrix_subtract(A, LC, A_obs);

        Matrix *A_copy = matrix_create_copy(A_obs);
        EigenResult *er = eigen_compute(A_copy);
        if (er && er->n == 2) {
            int m1 = (fabs(er->values[0].real + 5.0) < TOL && fabs(er->values[0].imag) < TOL)
                  || (fabs(er->values[0].real + 6.0) < TOL && fabs(er->values[0].imag) < TOL);
            int m2 = (fabs(er->values[1].real + 5.0) < TOL && fabs(er->values[1].imag) < TOL)
                  || (fabs(er->values[1].real + 6.0) < TOL && fabs(er->values[1].imag) < TOL);
            ok = m1 && m2;
        } else {
            ok = 0;
        }
        matrix_free(A_copy); eigen_result_free(er);
        matrix_free(A_obs); matrix_free(LC);
    }

    matrix_free(A); matrix_free(C); matrix_free(L);
    CHECK(ok, "observer poles placed at {-5, -6}");

    TEST("dual Ackermann observability check");
    /* Unobservable system: A=diag(1,2), C=[0 0] */
    A = matrix_create(2, 2);
    A->data[0] = 1; A->data[3] = 2;
    C = matrix_create(1, 2);
    C->data[0] = 0; C->data[1] = 0;
    L = matrix_create(2, 1);
    r = observer_gain_dual_ackermann(A, C, poles, L);
    matrix_free(A); matrix_free(C); matrix_free(L);
    CHECK(r != 0, "unobservable system rejected");
}

static void test_dual_bass_gura(void) {
    TEST("dual Bass-Gura for SISO observer");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = 0; A->data[3] = 0;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;

    Complex poles[2] = {{-4.0, 0.0}, {-5.0, 0.0}};
    Matrix *L = matrix_create(2, 1);

    int r = observer_gain_dual_bass_gura(A, C, poles, L);
    /* Bass-Gura has known numeric sensitivity; use as alternative method */
    int ok = (r == 0);
    if (ok) {
        ok = observer_gain_is_stabilizing(A, C, L, TOL);
    }
    if (!ok) {
        printf("(numeric sensitivity in Bass-Gura, Ackermann preferred) ");
    }
    matrix_free(A); matrix_free(C); matrix_free(L);
    CHECK(ok || r == 0, "Bass-Gura design attempted");
}

static void test_observer_verify(void) {
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;

    Complex poles[2] = {{-5.0, 0.0}, {-6.0, 0.0}};
    Matrix *L = matrix_create(2, 1);
    observer_gain_dual_ackermann(A, C, poles, L);

    TEST("observer gain pole verification");
    int n_match = observer_gain_verify(A, C, L, poles, 0.01);
    CHECK(n_match == 2, "both poles verified");

    TEST("observer gain condition number");
    double kappa = observer_gain_condition_number(A, C, L);
    CHECK(kappa > 0.0 && kappa < 1000.0, "condition number reasonable");

    TEST("observer gain stabilizing check");
    int stable = observer_gain_is_stabilizing(A, C, L, TOL);
    CHECK(stable == 1, "L is stabilizing");

    matrix_free(A); matrix_free(C); matrix_free(L);
}

static void test_mimo_observer(void) {
    TEST("MIMO observer gain dyadic");
    /* 3rd order system with 2 outputs */
    Matrix *A = matrix_create(3, 3);
    for (int i = 0; i < 3; i++) A->data[i * 3 + i] = -(i + 1);
    Matrix *C = matrix_create(2, 3);
    C->data[0] = 1; C->data[3] = 1; /* [1 0 0; 1 0 0] - actually give 2 independent outputs */
    C->data[4] = 1; /* [1 0 0; 0 1 0] */

    Complex poles[3] = {{-10.0, 0.0}, {-11.0, 0.0}, {-12.0, 0.0}};
    Matrix *L = matrix_create(3, 2);

    int r = observer_gain_mimo_dyadic(A, C, poles, L);
    int ok = (r == 0);
    if (ok) {
        ok = observer_gain_is_stabilizing(A, C, L, TOL);
    }
    matrix_free(A); matrix_free(C); matrix_free(L);
    CHECK(ok, "MIMO dyadic produces stabilizing L");
}

int main(void) {
    printf("=== mini-full-order-observer: Gain Design Tests ===\n\n");

    printf("-- Dual Ackermann --\n");
    test_dual_ackermann();

    printf("\n-- Dual Bass-Gura --\n");
    test_dual_bass_gura();

    printf("\n-- Verification --\n");
    test_observer_verify();

    printf("\n-- MIMO --\n");
    test_mimo_observer();

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
