/**
 * @file test_full_observer.c
 * @brief Tests for full-order observer lifecycle, dynamics, and convergence
 * @module mini-full-order-observer
 */

#include "full_order_observer.h"
#include "observer_gain.h"
#include "error_dynamics.h"
#include <stdio.h>
#include <stdlib.h>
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

static void test_observer_create(void) {
    TEST("observer_create/free 2nd order");
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    int ok = (obs && obs->n == 2 && obs->m == 1 && obs->p == 1
              && obs->A && obs->B && obs->C && obs->L && obs->A_obs);
    full_observer_free(obs);
    CHECK(ok, "2nd order observer allocation");

    TEST("observer_create NULL for n=0");
    obs = full_observer_create(0, 1, 1);
    CHECK(obs == NULL, "n=0 returns NULL");

    TEST("observer_create NULL for m=0");
    obs = full_observer_create(2, 0, 1);
    CHECK(obs == NULL, "m=0 returns NULL");
}

static void test_observer_set_system(void) {
    TEST("observer set system matrices");
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    int r = full_observer_set_system(obs, A, B, C);
    int ok = (r == 0
              && fabs(obs->A->data[0] - 0.0) < EPS
              && fabs(obs->A->data[1] - 1.0) < EPS
              && fabs(obs->A->data[2] + 2.0) < EPS
              && fabs(obs->A->data[3] + 3.0) < EPS);
    full_observer_free(obs);
    CHECK(ok, "A matrix set correctly");

    TEST("observer set gain");
    obs = full_observer_create(2, 1, 1);
    full_observer_set_system(obs, A, B, C);
    double L_dat[] = {8.0, 14.0};
    full_observer_set_gain(obs, L_dat);
    ok = (fabs(obs->L->data[0] - 8.0) < EPS
          && fabs(obs->L->data[1] - 14.0) < EPS);
    full_observer_free(obs);
    CHECK(ok, "L set to [8; 14]");
}

static void test_observer_error_dynamics(void) {
    TEST("observer compute error dynamics A_obs = A - L*C");
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    full_observer_set_system(obs, A, B, C);
    double L_dat[] = {8.0, 14.0};
    full_observer_set_gain(obs, L_dat);
    full_observer_compute_error_dynamics(obs);
    /* A_obs = A - L*C = [0 1; -2 -3] - [8;14]*[1 0] = [-8 1; -16 -3] */
    int ok = (fabs(obs->A_obs->data[0] + 8.0) < EPS
              && fabs(obs->A_obs->data[1] - 1.0) < EPS
              && fabs(obs->A_obs->data[2] + 16.0) < EPS
              && fabs(obs->A_obs->data[3] + 3.0) < EPS);
    full_observer_free(obs);
    CHECK(ok, "A_obs = [-8 1; -16 -3]");
}

static void test_observer_state(void) {
    TEST("observer state create/reset");
    ObserverState *st = observer_state_create(2, 1);
    int ok = (st && st->x_hat && st->y_hat && st->residual && st->x_err
              && st->x_hat->size == 2 && st->y_hat->size == 1);
    observer_state_reset(st);
    ok = ok && (fabs(st->x_hat->data[0]) < EPS && fabs(st->x_hat->data[1]) < EPS);
    observer_state_free(st);
    CHECK(ok, "state initialized to zero");

    TEST("observer state set initial");
    st = observer_state_create(2, 1);
    double x0[] = {1.0, -0.5};
    observer_state_set_initial(st, x0);
    ok = (fabs(st->x_hat->data[0] - 1.0) < EPS
          && fabs(st->x_hat->data[1] + 0.5) < EPS);
    observer_state_free(st);
    CHECK(ok, "x_hat(0) = [1; -0.5]");
}

static void test_observer_stability(void) {
    TEST("observer stability check");
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    full_observer_set_system(obs, A, B, C);
    double L_dat[] = {8.0, 14.0};
    full_observer_set_gain(obs, L_dat);
    full_observer_compute_error_dynamics(obs);
    int stable = observer_is_stable(obs, TOL);
    full_observer_free(obs);
    CHECK(stable == 1, "observer stable with L=[8;14]");

    TEST("observer convergence rate");
    obs = full_observer_create(2, 1, 1);
    full_observer_set_system(obs, A, B, C);
    full_observer_set_gain(obs, L_dat);
    full_observer_compute_error_dynamics(obs);
    double alpha = observer_convergence_rate(obs);
    /* L=[8;14] gives A_obs=[-8 1; -16 -3], eigenvalues ≈ -5, -6 */
    /* convergence rate = 5 (slowest eigenvalue magnitude) */
    int ok = (alpha > 0.0 && alpha < 10.0);
    full_observer_free(obs);
    CHECK(ok, "convergence rate positive");
}

static void test_observer_step(void) {
    TEST("observer euler step convergence");
    FullOrderObserver *obs = full_observer_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    full_observer_set_system(obs, A, B, C);
    double L_dat[] = {8.0, 14.0};
    full_observer_set_gain(obs, L_dat);
    full_observer_compute_error_dynamics(obs);

    ObserverState *st = observer_state_create(2, 1);
    double x0[] = {0.5, -0.3}; /* initial guess away from true state */
    observer_state_set_initial(st, x0);

    Vector *u = vector_create(1);
    u->data[0] = 0.0;
    Vector *y = vector_create(1);
    y->data[0] = 0.0; /* true state is at origin, so y = 0 */

    /* Run observer for many steps - should converge to origin */
    double dt = 0.01;
    for (int k = 0; k < 500; k++)
        observer_step_euler(obs, st, u, y, dt);

    /* After 5 seconds, estimate should be near true state (origin) */
    int ok = (vector_norm_l2(st->x_hat) < 0.01);

    full_observer_free(obs);
    observer_state_free(st);
    vector_free(u);
    vector_free(y);
    CHECK(ok, "estimate converges to origin");

    TEST("observer RK4 step convergence");
    obs = full_observer_create(2, 1, 1);
    full_observer_set_system(obs, A, B, C);
    full_observer_set_gain(obs, L_dat);
    full_observer_compute_error_dynamics(obs);

    st = observer_state_create(2, 1);
    observer_state_set_initial(st, x0);

    u = vector_create(1); u->data[0] = 0.0;
    y = vector_create(1); y->data[0] = 0.0;

    for (int k = 0; k < 500; k++)
        observer_step_rk4(obs, st, u, y, dt);

    ok = (vector_norm_l2(st->x_hat) < 0.01);

    full_observer_free(obs);
    observer_state_free(st);
    vector_free(u);
    vector_free(y);
    CHECK(ok, "RK4 estimate converges to origin");
}

int main(void) {
    printf("=== mini-full-order-observer: Test Suite ===\n\n");

    printf("-- Observer Create/Set --\n");
    test_observer_create();
    test_observer_set_system();
    test_observer_error_dynamics();

    printf("\n-- Observer State --\n");
    test_observer_state();

    printf("\n-- Observer Stability --\n");
    test_observer_stability();

    printf("\n-- Observer Step Integration --\n");
    test_observer_step();

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
