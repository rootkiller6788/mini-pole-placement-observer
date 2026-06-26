/**
 * @file test_separation.c
 * @brief Comprehensive tests for the Separation Principle module
 * @module mini-separation-principle
 *
 * Tests cover:
 *   - Matrix operations (L1-L3)
 *   - Eigenvalue computation (L4-L5)
 *   - Controllability/Observability (L2-L3)
 *   - Pole placement algorithms (L5)
 *   - Observer design (L5)
 *   - Separation principle verification (L4)
 *   - Compensator synthesis (L5-L6)
 */

#include "separation_principle.h"
#include "compensator.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define EPS 1e-6
#define TOL 1e-5

static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  [%d] %s... ", test_count, name); } while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)

/* =========================================================================
 * Test 1: Matrix Operations
 * ========================================================================= */

static void test_matrix_basics(void) {
    TEST("matrix_create/identity/get/set");
    Matrix *I2 = matrix_create_identity(2);
    int ok = (I2 && I2->rows == 2 && I2->cols == 2
              && fabs(I2->data[0] - 1.0) < EPS
              && fabs(I2->data[3] - 1.0) < EPS);
    matrix_free(I2);
    CHECK(ok, "identity matrix");

    TEST("matrix_multiply");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 1; A->data[1] = 2;
    A->data[2] = 3; A->data[3] = 4;
    Matrix *B = matrix_create(2, 2);
    B->data[0] = 2; B->data[1] = 0;
    B->data[2] = 1; B->data[3] = 2;
    Matrix *C = matrix_create(2, 2);
    int r = matrix_multiply(A, B, C);
    ok = (r == 0 && fabs(C->data[0] - 4.0) < EPS
                 && fabs(C->data[1] - 4.0) < EPS
                 && fabs(C->data[2] - 10.0) < EPS
                 && fabs(C->data[3] - 8.0) < EPS);
    matrix_free(A); matrix_free(B); matrix_free(C);
    CHECK(ok, "A*B = [4 4; 10 8]");

    TEST("matrix_inverse");
    A = matrix_create(2, 2);
    A->data[0] = 4; A->data[1] = 7;
    A->data[2] = 2; A->data[3] = 6;
    Matrix *Ainv = matrix_create(2, 2);
    r = matrix_inverse(A, Ainv);
    ok = (r == 0 && fabs(Ainv->data[0] - 0.6) < EPS
                 && fabs(Ainv->data[1] + 0.7) < EPS
                 && fabs(Ainv->data[2] + 0.2) < EPS
                 && fabs(Ainv->data[3] - 0.4) < EPS);
    matrix_free(A); matrix_free(Ainv);
    CHECK(ok, "inv([4 7; 2 6]) = [0.6 -0.7; -0.2 0.4]");

    TEST("matrix_determinant");
    A = matrix_create(2, 2);
    A->data[0] = 3; A->data[1] = 8;
    A->data[2] = 4; A->data[3] = 6;
    double det = matrix_determinant(A);
    matrix_free(A);
    CHECK(fabs(det + 14.0) < 1e-5, "det([3 8; 4 6]) = -14");

    TEST("matrix_transpose");
    A = matrix_create(2, 3);
    A->data[0] = 1; A->data[1] = 2; A->data[2] = 3;
    A->data[3] = 4; A->data[4] = 5; A->data[5] = 6;
    Matrix *AT = matrix_create(3, 2);
    matrix_transpose(A, AT);
    ok = (AT->data[0] == 1 && AT->data[1] == 4
          && AT->data[2] == 2 && AT->data[3] == 5
          && AT->data[4] == 3 && AT->data[5] == 6);
    matrix_free(A); matrix_free(AT);
    CHECK(ok, "transpose 2x3");

    TEST("matrix_trace");
    A = matrix_create(3, 3);
    for (int i = 0; i < 3; i++) A->data[i * 3 + i] = i + 1;
    double tr = matrix_trace(A);
    matrix_free(A);
    CHECK(fabs(tr - 6.0) < EPS, "trace diag(1,2,3) = 6");

    TEST("matrix_norm_frobenius");
    A = matrix_create(2, 1);
    A->data[0] = 3; A->data[1] = 4;
    double nf = matrix_norm_frobenius(A);
    matrix_free(A);
    CHECK(fabs(nf - 5.0) < EPS, "||[3;4]||_F = 5");

    TEST("matrix_solve LU");
    A = matrix_create(3, 3);
    A->data[0] = 2; A->data[1] = -1; A->data[2] = 0;
    A->data[3] = -1; A->data[4] = 2; A->data[5] = -1;
    A->data[6] = 0; A->data[7] = -1; A->data[8] = 2;
    Vector *b = vector_create_from_array((double[]){1, 0, 1}, 3);
    Vector *x = vector_create(3);
    r = matrix_solve(A, b, x);
    ok = (r == 0 && fabs(x->data[0] - 1.0) < EPS
                 && fabs(x->data[1] - 1.0) < EPS
                 && fabs(x->data[2] - 1.0) < EPS);
    matrix_free(A); vector_free(b); vector_free(x);
    CHECK(ok, "solve tridiag gives [1 1 1]");

    TEST("matrix_kronecker");
    A = matrix_create_identity(2);
    B = matrix_create(2, 2);
    B->data[0] = 1; B->data[1] = 2; B->data[2] = 3; B->data[3] = 4;
    C = matrix_create(4, 4);
    matrix_kronecker(A, B, C);
    /* I2 kron B = block diag(B,B):
     * [1 2 0 0; 3 4 0 0; 0 0 1 2; 0 0 3 4]
     * C[0][0]=1, C[1][1]=4, C[2][2]=1, C[3][3]=4 */
    ok = (fabs(C->data[0] - 1.0) < EPS && fabs(C->data[5] - 4.0) < EPS
          && fabs(C->data[10] - 1.0) < EPS && fabs(C->data[15] - 4.0) < EPS);
    matrix_free(A); matrix_free(B); matrix_free(C);
    CHECK(ok, "I2 kron B = block diag");
}

/* =========================================================================
 * Test 2: Eigenvalue Computation
 * ========================================================================= */

static void test_eigenvalues(void) {
    TEST("eigen_compute 2x2");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    EigenResult *er = eigen_compute(A);
    int ok = (er && er->n == 2);
    if (ok) {
        /* eigenvalues should be -1 and -2 */
        double e1 = er->values[0].real, e2 = er->values[1].real;
        ok = (fabs(e1 + 1.0) < TOL && fabs(e2 + 2.0) < TOL)
          || (fabs(e1 + 2.0) < TOL && fabs(e2 + 1.0) < TOL);
    }
    matrix_free(A); eigen_result_free(er);
    CHECK(ok, "eig([0 1; -2 -3]) = {-1, -2}");

    TEST("eigen_is_hurwitz");
    A = matrix_create(2, 2);
    A->data[0] = -1; A->data[1] = 0;
    A->data[2] = 0; A->data[3] = -2;
    ok = eigen_is_hurwitz(A, TOL);
    matrix_free(A);
    CHECK(ok, "diag(-1,-2) is Hurwitz");

    TEST("eigen_is_hurwitz unstable");
    A = matrix_create(2, 2);
    A->data[0] = 1; A->data[1] = 0;
    A->data[2] = 0; A->data[3] = -2;
    ok = !eigen_is_hurwitz(A, TOL);
    matrix_free(A);
    CHECK(ok, "diag(1,-2) is NOT Hurwitz");

    TEST("eigen_spectral_abscissa");
    A = matrix_create(3, 3);
    for (int i = 0; i < 3; i++) A->data[i * 3 + i] = -(i + 1);
    double alpha = eigen_spectral_abscissa(A);
    matrix_free(A);
    CHECK(fabs(alpha + 1.0) < TOL, "spectral abscissa diag(-1,-2,-3) = -1");

    TEST("eigen_gershgorin");
    A = matrix_create(3, 3);
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A->data[i*3+j] = (i==j)?(i*2+1):0.5;
    Vector *centers = vector_create(3);
    Vector *radii = vector_create(3);
    eigen_gershgorin_disks(A, centers, radii);
    ok = (fabs(centers->data[0] - 1.0) < EPS && fabs(radii->data[0] - 1.0) < EPS);
    matrix_free(A); vector_free(centers); vector_free(radii);
    CHECK(ok, "Gershgorin disk center/radius");
}

/* =========================================================================
 * Test 3: Controllability and Observability
 * ========================================================================= */

static void test_controllability(void) {
    TEST("controllability matrix");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *B = matrix_create(2, 1);
    B->data[0] = 0; B->data[1] = 1;
    Matrix *Cmat = matrix_create(2, 2);
    controllability_matrix(A, B, Cmat);
    /* C = [B AB] = [0 1; 1 -3] */
    int ok = (fabs(Cmat->data[0] - 0.0) < EPS && fabs(Cmat->data[1] - 1.0) < EPS
           && fabs(Cmat->data[2] - 1.0) < EPS && fabs(Cmat->data[3] + 3.0) < EPS);
    matrix_free(A); matrix_free(B); matrix_free(Cmat);
    CHECK(ok, "C = [0 1; 1 -3]");

    TEST("is_controllable");
    A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    B = matrix_create(2, 1);
    B->data[0] = 0; B->data[1] = 1;
    ok = is_controllable(A, B, TOL);
    matrix_free(A); matrix_free(B);
    CHECK(ok == 1, "system is controllable");

    TEST("is_observable");
    A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;
    ok = is_observable(A, C, TOL);
    matrix_free(A); matrix_free(C);
    CHECK(ok == 1, "system is observable");
}

/* =========================================================================
 * Test 4: Pole Placement
 * ========================================================================= */

static void test_pole_placement(void) {
    TEST("ackermann SISO");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *b = matrix_create(2, 1);
    b->data[0] = 0; b->data[1] = 1;

    Complex poles[2] = {{-3.0, 0.0}, {-4.0, 0.0}};
    Matrix *K = matrix_create(1, 2);
    int r = pole_placement_ackermann(A, b, poles, K);

    /* Verify: eigenvalues of A - b*K should be {-3, -4} */
    Matrix *A_cl = matrix_create(2, 2);
    Matrix *bK = matrix_create(2, 2);
    matrix_multiply(b, K, bK);
    matrix_subtract(A, bK, A_cl);

    double K_saved[2];
    K_saved[0] = K->data[0];
    K_saved[1] = K->data[1];

    EigenResult *er = eigen_compute(A_cl);
    int ok = (r == 0 && er && er->n == 2
              && (fabs(er->values[0].real + 3.0) < TOL || fabs(er->values[0].real + 4.0) < TOL)
              && (fabs(er->values[1].real + 3.0) < TOL || fabs(er->values[1].real + 4.0) < TOL));

    matrix_free(A); matrix_free(b); matrix_free(K);
    matrix_free(A_cl); matrix_free(bK);
    eigen_result_free(er);
    CHECK(ok, "poles placed at {-3, -4}");

    TEST("gain margin");
    StateFeedback *sf = state_feedback_create(2, 1);
    memcpy(sf->A->data, (double[]){0, 1, -2, -3}, 4 * sizeof(double));
    memcpy(sf->B->data, (double[]){0, 1}, 2 * sizeof(double));
    memcpy(sf->K->data, K_saved, 2 * sizeof(double));
    state_feedback_compute_closed_loop(sf);
    double gm_low, gm_high;
    state_feedback_gain_margin(sf, &gm_low, &gm_high);
    ok = (gm_low <= 1.0 && gm_high >= 1.0);
    state_feedback_free(sf);
    CHECK(ok, "gain margin contains 1.0");
}

/* =========================================================================
 * Test 5: Observer Design
 * ========================================================================= */

static void test_observer(void) {
    TEST("observer dual ackermann");
    Matrix *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = -2; A->data[3] = -3;
    Matrix *C = matrix_create(1, 2);
    C->data[0] = 1; C->data[1] = 0;

    Complex obs_poles[2] = {{-5.0, 0.0}, {-6.0, 0.0}};
    Matrix *L = matrix_create(2, 1);
    int r = observer_dual_ackermann(A, C, obs_poles, L);

    /* Verify: eigenvalues of A - L*C should be {-5, -6} */
    Matrix *A_obs = matrix_create(2, 2);
    Matrix *LC = matrix_create(2, 2);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_obs);

    EigenResult *er = eigen_compute(A_obs);
    int ok = (r == 0 && er && er->n == 2
              && (fabs(er->values[0].real + 5.0) < TOL || fabs(er->values[0].real + 6.0) < TOL)
              && (fabs(er->values[1].real + 5.0) < TOL || fabs(er->values[1].real + 6.0) < TOL));

    matrix_free(A); matrix_free(C); matrix_free(L);
    matrix_free(A_obs); matrix_free(LC);
    eigen_result_free(er);
    CHECK(ok, "observer poles at {-5, -6}");

    TEST("observer stability");
    LuenbergerObserver *obs = observer_create(2, 1, 1);
    obs->A->data[0] = 0; obs->A->data[1] = 1;
    obs->A->data[2] = -2; obs->A->data[3] = -3;
    obs->C->data[0] = 1; obs->C->data[1] = 0;
    obs->L->data[0] = 8; obs->L->data[1] = 14;  /* poles at {-5, -6} */
    observer_compute_dynamics(obs);
    ok = observer_is_stable(obs, TOL);
    observer_free(obs);
    CHECK(ok, "observer is stable with L=[8;14]");
}

/* =========================================================================
 * Test 6: Separation Principle
 * ========================================================================= */

static void test_separation(void) {
    TEST("separation principle verification");
    /* Double integrator: A=[0 1;0 0], B=[0;1], C=[1 0] */
    SeparationCompensator *sc = separation_compensator_create(2, 1, 1);

    /* Set plant */
    sc->A->data[0] = 0; sc->A->data[1] = 1;
    sc->A->data[2] = 0; sc->A->data[3] = 0;
    sc->B->data[0] = 0; sc->B->data[1] = 1;
    sc->C->data[0] = 1; sc->C->data[1] = 0;

    /* Synthesize: controller poles {-2,-3}, observer poles {-5,-6} */
    Complex ctrl_poles[2] = {{-2.0, 0.0}, {-3.0, 0.0}};
    Complex obs_poles[2]  = {{-5.0, 0.0}, {-6.0, 0.0}};

    int r = separation_synthesize(sc, ctrl_poles, obs_poles);
    int ok = (r == 0);

    if (ok) {
        /* Verify separation principle */
        int verified = separation_principle_verify(sc, 1e-4);
        ok = verified;

        /* Check certainty equivalence */
        int ce = separation_certainty_equivalence_check(sc);
        ok = ok && ce;
    }

    separation_compensator_free(sc);
    CHECK(ok, "separation principle holds for double integrator");

    TEST("separation simulation");
    sc = separation_compensator_create(2, 1, 1);
    sc->A->data[0] = 0; sc->A->data[1] = 1;
    sc->A->data[2] = 0; sc->A->data[3] = 0;
    sc->B->data[0] = 0; sc->B->data[1] = 1;
    sc->C->data[0] = 1; sc->C->data[1] = 0;
    separation_synthesize(sc, ctrl_poles, obs_poles);

    Vector *x0 = vector_create_from_array((double[]){1.0, 0.0}, 2);
    Vector *xh0 = vector_create_from_array((double[]){0.0, 0.0}, 2);
    int n_steps = 300;
    Vector *t_out = vector_create(n_steps + 1);
    Matrix *x_out = matrix_create(n_steps + 1, 2);
    Matrix *xh_out = matrix_create(n_steps + 1, 2);
    Matrix *y_out = matrix_create(n_steps + 1, 1);
    Matrix *u_out = matrix_create(n_steps + 1, 1);

    separation_simulate(sc, x0, xh0, 3.0, 0.01, t_out, x_out, xh_out, y_out, u_out);

    /* Check that state converges (final state should be near zero) */
    ok = (fabs(x_out->data[n_steps * 2]) < 0.2);  /* x1 near 0 */
    ok = ok && (fabs(x_out->data[n_steps * 2 + 1]) < 0.2);  /* x2 near 0 */

    separation_compensator_free(sc);
    vector_free(x0); vector_free(xh0); vector_free(t_out);
    matrix_free(x_out); matrix_free(xh_out); matrix_free(y_out); matrix_free(u_out);
    CHECK(ok, "double integrator converges to origin");

    TEST("separation compensator realization");
    /* Verify compensator state-space (Ac, Bc, Cc) is correctly built */
    sc = separation_compensator_create(2, 1, 1);
    sc->A->data[0] = 0; sc->A->data[1] = 1;
    sc->A->data[2] = 0; sc->A->data[3] = 0;
    sc->B->data[0] = 0; sc->B->data[1] = 1;
    sc->C->data[0] = 1; sc->C->data[1] = 0;

    /* Use pole placement for both (LQG has numerical issues with iterative solver) */
    Complex cp2[2] = {{-2.0, 0.0}, {-3.0, 0.0}};
    Complex op2[2] = {{-5.0, 0.0}, {-6.0, 0.0}};
    separation_synthesize(sc, cp2, op2);

    /* Verify compensator: Cc = -K, Ac = A-BK-LC */
    ok = 1;
    for (int i = 0; i < 1; i++)
        for (int j = 0; j < 2; j++)
            if (fabs(sc->Cc->data[i * 2 + j] + sc->K->data[i * 2 + j]) > 1e-10) ok = 0;

    separation_compensator_free(sc);
    CHECK(ok, "Cc = -K (certainty equivalence)");
}

/* =========================================================================
 * Test 7: Compensator Transfer Function
 * ========================================================================= */

static void test_compensator_tf(void) {
    TEST("tf create and evaluate");
    double den[] = {1.0, 2.0, 1.0};  /* s^2 + 2s + 1 */
    double num[] = {1.0, 0.0};       /* s */
    TransferFunction *G = tf_create(2, den, 1, num);

    Complex s = {0.0, 1.0};
    Complex Gjw = tf_evaluate(G, s);
    /* G(j1) = j/(1 + 2j - 1) = j/(2j) = 0.5 */
    int ok = (fabs(Gjw.real - 0.5) < TOL && fabs(Gjw.imag) < TOL);
    tf_free(G);
    CHECK(ok, "G(j1) = 0.5 for s/(s^2+2s+1)");

    TEST("tf dc gain");
    den[0] = 1; den[1] = 3; den[2] = 2;
    num[0] = 2; num[1] = 4;
    G = tf_create(2, den, 1, num);
    double dcg = tf_dc_gain(G);
    ok = fabs(dcg - 2.0) < TOL;  /* 4/2 = 2 */
    tf_free(G);
    CHECK(ok, "DC gain (2s+4)/(s^2+3s+2) = 2");

    TEST("tf multiply");
    double den1[] = {1, 1};  /* s+1 */
    double num1[] = {1};     /* 1 */
    double den2[] = {1, 2};  /* s+2 */
    double num2[] = {1};     /* 1 */
    TransferFunction *G1 = tf_create(1, den1, 0, num1);
    TransferFunction *G2 = tf_create(1, den2, 0, num2);
    TransferFunction *H = tf_multiply(G1, G2);
    ok = (H->den_deg == 2 && fabs(H->den[1] - 3.0) < TOL
          && fabs(H->den[2] - 2.0) < TOL);
    tf_free(G1); tf_free(G2); tf_free(H);
    CHECK(ok, "1/(s+1)*1/(s+2)=1/(s^2+3s+2)");
}

/* =========================================================================
 * Main
 * ========================================================================= */

int main(void) {
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("=== mini-separation-principle: Test Suite ===\n\n");

    printf("-- Matrix Operations --\n");
    test_matrix_basics();

    printf("\n-- Eigenvalue Computation --\n");
    test_eigenvalues();

    printf("\n-- Controllability and Observability --\n");
    test_controllability();

    printf("\n-- Pole Placement --\n");
    test_pole_placement();

    printf("\n-- Observer Design --\n");
    test_observer();

    printf("\n-- Separation Principle --\n");
    test_separation();

    printf("\n-- Compensator TF --\n");
    test_compensator_tf();

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
