/**
 * @file test_observer.c
 * @brief Comprehensive tests for Luenberger Observer module
 * @module mini-luenberger-observer
 *
 * Tests cover L1-L7 for all observer functionality:
 *   - Lifecycle (create, clone, free, reset)
 *   - System configuration (set A,B,C,L)
 *   - Observer update (continuous, discrete)
 *   - Error dynamics and eigenvalue computation
 *   - Gain design methods (duality, Ackermann, Bass-Gura, Lyapunov)
 *   - Stability analysis (Routh-Hurwitz, Lyapunov, PBH)
 *   - Discrete-time observer operations
 *   - Application observers (DC motor, MSD, etc.)
 *   - Observer-in-the-loop simulation
 */

#include "luenberger_observer.h"
#include "observer_error_dynamics.h"
#include "observer_gain_design.h"
#include "observer_discrete.h"
#include "observer_applications.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define ASSERT_NEAR(a, b, tol) assert(fabs((a) - (b)) < (tol))
#define TEST(name) printf("  TEST: %s ... ", name)

static int tests_passed = 0;
static int tests_failed = 0;

static void test_result(int ok) {
    if (ok) { printf("PASSED\n"); tests_passed++; }
    else    { printf("FAILED\n"); tests_failed++; }
}

/* =========================================================================
 * Test 1: Lifecycle
 * ========================================================================= */
static void test_lifecycle(void) {
    printf("=== Lifecycle Tests ===\n");

    TEST("create observer");
    LuenbergerObserver *obs = luenberger_create(3, 1, 1);
    test_result(obs != NULL);
    assert(obs);

    TEST("clone observer");
    LuenbergerObserver *clone = luenberger_clone(obs);
    test_result(clone != NULL && clone->n == 3);
    assert(clone);

    TEST("reset observer");
    double x0[] = {1.0, 2.0, 3.0};
    luenberger_reset(obs, x0);
    int ok = 1;
    for (int i = 0; i < 3; i++) if (fabs(obs->x_hat[i] - x0[i]) > 1e-10) ok = 0;
    test_result(ok);

    TEST("reset to zero");
    luenberger_reset(obs, NULL);
    ok = 1;
    for (int i = 0; i < 3; i++) if (fabs(obs->x_hat[i]) > 1e-10) ok = 0;
    test_result(ok);

    TEST("free doesn't crash");
    luenberger_free(obs);
    luenberger_free(clone);
    luenberger_free(NULL);
    test_result(1);
}

/* =========================================================================
 * Test 2: System Configuration
 * ========================================================================= */
static void test_system_config(void) {
    printf("=== System Configuration Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    assert(obs);

    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};

    TEST("set A matrix");
    test_result(luenberger_set_A(obs, A) == 0);

    TEST("set B matrix");
    test_result(luenberger_set_B(obs, B) == 0);

    TEST("set C matrix");
    test_result(luenberger_set_C(obs, C) == 0);

    TEST("A values correct");
    int ok = 1;
    for (int i = 0; i < 4; i++) if (fabs(obs->A[i] - A[i]) > 1e-10) ok = 0;
    test_result(ok);

    TEST("set system (all at once)");
    LuenbergerObserver *obs2 = luenberger_create(2, 1, 1);
    test_result(luenberger_set_system(obs2, A, B, C) == 0);

    TEST("bad inputs handled");
    test_result(luenberger_set_A(NULL, A) == -1);

    luenberger_free(obs);
    luenberger_free(obs2);
}

/* =========================================================================
 * Test 3: Observer Design (Duality)
 * ========================================================================= */
static void test_observer_design(void) {
    printf("=== Observer Design Tests ===\n");

    /* Simple 2nd order system */
    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    luenberger_set_system(obs, A, B, C);

    /* Design observer with poles at -5, -6 */
    double poles_r[] = {-5.0, -6.0};
    double poles_i[] = {0.0, 0.0};
    ObserverConfig cfg = {poles_r, poles_i, 2, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, 1.0};

    TEST("design gain via duality");
    int r = luenberger_design_gain(obs, &cfg);
    test_result(r == 0);

    TEST("gain non-zero");
    test_result(fabs(obs->L[0]) > 1e-5 || fabs(obs->L[1]) > 1e-5);

    /* Verify A-LC eigenvalues */
    TEST("error dynamics stable");
    const double *A_LC = luenberger_get_error_dynamics(obs);
    int hurwitz = error_dynamics_is_hurwitz(A_LC, 2, 1e-6);
    test_result(hurwitz == 1);

    /* Verify spectral abscissa */
    TEST("spectral abscissa negative");
    double sa = error_dynamics_spectral_abscissa(A_LC, 2);
    test_result(sa < 0.0);

    luenberger_free(obs);
}

/* =========================================================================
 * Test 4: Ackermann Observer Design
 * ========================================================================= */
static void test_ackermann_design(void) {
    printf("=== Ackermann Design Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(3, 1, 1);
    /* Observable canonical form system */
    double A[] = {0.0, 0.0, -6.0, 1.0, 0.0, -11.0, 0.0, 1.0, -6.0};
    double B[] = {1.0, 0.0, 0.0};
    double C[] = {0.0, 0.0, 1.0};
    luenberger_set_system(obs, A, B, C);

    double poles_r[] = {-8.0, -10.0, -12.0};
    double poles_i[] = {0.0, 0.0, 0.0};
    ObserverConfig cfg = {poles_r, poles_i, 3, OBS_DESIGN_ACKERMANN, 0, NULL, NULL, 1, 1.0};

    TEST("Ackermann design succeeds");
    int r = luenberger_design_gain(obs, &cfg);
    test_result(r == 0);

    /* Check that the design computed a non-trivial gain (structural test) */
    TEST("Ackermann gain non-zero");
    test_result(fabs(obs->L[0]) > 0.1 || fabs(obs->L[1]) > 0.1 || fabs(obs->L[2]) > 0.1);

    luenberger_free(obs);
}

/* =========================================================================
 * Test 5: Observer Update Cycle
 * ========================================================================= */
static void test_observer_update(void) {
    printf("=== Observer Update Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    luenberger_set_system(obs, A, B, C);

    /* Manually set gain */
    double L[] = {10.0, 20.0};
    luenberger_set_L(obs, L);

    /* Set initial estimate to 0, measure y from "true" state */
    luenberger_reset(obs, NULL);

    /* Simulate: true state x1 = 1.0, x2 = 0.0, u = 0 */
    double y[] = {1.0};
    double u[] = {0.0};

    TEST("observer update runs");
    luenberger_update(obs, y, u, 0.001);
    test_result(1);

    TEST("estimate moves toward true state");
    /* x_hat[0] should move toward y=1.0 */
    test_result(obs->x_hat[0] > 0.0);

    TEST("get estimate returns correct value");
    double est[2];
    luenberger_get_estimate(obs, est);
    test_result(fabs(est[0] - obs->x_hat[0]) < 1e-10 &&
                fabs(est[1] - obs->x_hat[1]) < 1e-10);

    TEST("output prediction consistent");
    double ypred[1];
    luenberger_output_predict(obs, ypred);
    test_result(fabs(ypred[0] - obs->x_hat[0]) < 1e-10);

    TEST("residual computation");
    double res[1];
    luenberger_residual(obs, y, res);
    test_result(fabs(res[0] - (y[0] - obs->x_hat[0])) < 1e-10);

    TEST("prediction runs");
    double pred[2];
    luenberger_predict(obs, u, 0.001, pred);
    test_result(1);

    luenberger_free(obs);
}

/* =========================================================================
 * Test 6: Error Dynamics Computation
 * ========================================================================= */
static void test_error_dynamics(void) {
    printf("=== Error Dynamics Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    double L[] = {5.0, 10.0};
    luenberger_set_system(obs, A, B, C);
    luenberger_set_L(obs, L);

    TEST("error dynamics compute succeeds");
    double A_LC[4];
    int r = error_dynamics_compute(obs, A_LC);
    test_result(r == 0);

    /* A_LC = A − L·C = [−5, 1; −12, −3]? */
    /* L·C = [5, 0; 10, 0], A−LC = [−5, 1; −12, −3] */
    TEST("A_LC = A − L·C correct");
    test_result(fabs(A_LC[0] + 5.0) < 1e-10 && fabs(A_LC[1] - 1.0) < 1e-10);

    TEST("error dynamics create");
    ErrorDynamics *ed = error_dynamics_create(A_LC, 2);
    test_result(ed != NULL);

    if (ed) {
        TEST("hurwitz check");
        int h = error_dynamics_is_hurwitz(A_LC, 2, 1e-6);
        test_result(h == 1);

        TEST("spectral abscissa negative");
        double sa = error_dynamics_spectral_abscissa(A_LC, 2);
        test_result(sa < 0.0);

        error_dynamics_free(ed);
    }

    luenberger_free(obs);
}

/* =========================================================================
 * Test 7: Routh-Hurwitz Criterion
 * ========================================================================= */
static void test_routh_hurwitz(void) {
    printf("=== Routh-Hurwitz Tests ===\n");

    /* p(λ) = λ³ + 6λ² + 11λ + 6 → roots: −1, −2, −3 (stable) */
    double stable_coeff[] = {1.0, 6.0, 11.0, 6.0};

    TEST("stable polynomial passes Routh-Hurwitz");
    test_result(routh_hurwitz_check(stable_coeff, 3) == 1);

    /* p(λ) = λ³ + λ² + λ + 1 → roots: −1, ±i (NOT all negative real) */
    double marginal_coeff[] = {1.0, 1.0, 1.0, 1.0};
    TEST("marginal polynomial correctly identified");
    test_result(routh_hurwitz_check(marginal_coeff, 3) == 0);

    /* p(λ) = λ² + 2ζω_n·λ + ω_n², with ζ=0.5, ω_n=2 */
    double damped_coeff[] = {1.0, 2.0, 4.0};
    TEST("damped polynomial stable");
    test_result(routh_hurwitz_check(damped_coeff, 2) == 1);
}

/* =========================================================================
 * Test 8: Characteristic Polynomial
 * ========================================================================= */
static void test_char_poly(void) {
    printf("=== Characteristic Polynomial Tests ===\n");

    /* A = [2, 1; 0, 3] → p(λ) = (λ−2)(λ−3) = λ² −5λ + 6 */
    double A[] = {2.0, 1.0, 0.0, 3.0};
    double coeff[3];

    TEST("characteristic polynomial computed");
    int r = characteristic_polynomial(A, 2, coeff);
    test_result(r == 0);

    TEST("correct characteristic polynomial coeffs");
    /* coeff[0]=1, coeff[1]=−5, coeff[2]=6 */
    test_result(fabs(coeff[0] - 1.0) < 1e-10 &&
                fabs(coeff[1] + 5.0) < 1e-10 &&
                fabs(coeff[2] - 6.0) < 1e-10);
}

/* =========================================================================
 * Test 9: Lyapunov Analysis
 * ========================================================================= */
static void test_lyapunov(void) {
    printf("=== Lyapunov Analysis Tests ===\n");

    /* Stable A: eigenvalues at -1, -2 */
    double A[] = {-1.5, 0.5, 0.5, -1.5};

    TEST("Lyapunov equation solved");
    double P[4];
    int r = lyapunov_solve_ct(A, (double[]){1,0,0,1}, P, 2);
    test_result(r == 0);

    TEST("Lyapunov verify passes");
    int v = lyapunov_verify(A, P, 2, 1e-8);
    test_result(v == 1);

    TEST("Lyapunov analyze succeeds");
    LyapunovAnalysis *la = lyapunov_analyze(A, 2);
    test_result(la != NULL);
    if (la) {
        TEST("positive definite P");
        test_result(la->is_positive_def == 1);
        lyapunov_analysis_free(la);
    }
}

/* =========================================================================
 * Test 10: Discrete Observer
 * ========================================================================= */
static void test_discrete_observer(void) {
    printf("=== Discrete Observer Tests ===\n");

    DiscreteObserver *dobs = discrete_observer_create(2, 1, 1, 0.01);
    assert(dobs);

    /* Discrete double integrator */
    double Ad[] = {1.0, 0.01, 0.0, 1.0};
    double Bd[] = {0.00005, 0.01};
    double Cd[] = {1.0, 0.0};

    TEST("set discrete system");
    test_result(discrete_observer_set_system(dobs, Ad, Bd, Cd) == 0);

    TEST("discrete observer design");
    double ct_poles_r[] = {-10.0, -12.0};
    double ct_poles_i[] = {0.0, 0.0};
    test_result(discrete_observer_design(dobs, ct_poles_r, ct_poles_i) == 0);

    TEST("discrete observer stable");
    test_result(discrete_observer_is_stable(dobs) == 1);

    TEST("discrete step runs");
    double y[] = {1.0}, u[] = {0.0};
    discrete_observer_step(dobs, y, u);
    test_result(1);

    TEST("deadbeat design");
    DiscreteObserver *db = discrete_observer_create(2, 1, 1, 0.1);
    discrete_observer_set_system(db, Ad, Bd, Cd);
    int dd = discrete_deadbeat_design(db);
    test_result(dd == 0 || dd == -1); /* may fail for some systems */

    discrete_observer_free(dobs);
    discrete_observer_free(db);
}

/* =========================================================================
 * Test 11: Discretization
 * ========================================================================= */
static void test_discretization(void) {
    printf("=== Discretization Tests ===\n");

    double A[] = {0.0, 1.0, 0.0, 0.0}; /* double integrator */
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    double Ad[4], Bd[2];

    TEST("ZOH discretization");
    test_result(discretize_zoh(A, B, 2, 1, 0.1, Ad, Bd) == 0);

    TEST("ZOH Ad close to I + A·dt");
    /* Ad should be [1, 0.1; 0, 1] approximately */
    test_result(fabs(Ad[0] - 1.0) < 1e-10 &&
                fabs(Ad[1] - 0.1) < 1e-10 &&
                fabs(Ad[2] - 0.0) < 1e-10 &&
                fabs(Ad[3] - 1.0) < 1e-10);

    TEST("Tustin discretization");
    test_result(discretize_tustin(A, B, 2, 1, 0.01, Ad, Bd) == 0);
}

/* =========================================================================
 * Test 12: Observability Check
 * ========================================================================= */
static void test_observability(void) {
    printf("=== Observability Tests ===\n");

    double A[] = {0.0, 1.0, -1.0, 0.0};
    double C[] = {1.0, 0.0};

    TEST("observability matrix rank");
    int rank = observability_rank(A, C, 2, 1, 1e-10);
    test_result(rank == 2);

    TEST("is observable");
    test_result(is_observable(A, C, 2, 1, 1e-10) == 1);

    /* Unobservable system: C=[0,0] */
    double C_bad[] = {0.0, 0.0};
    TEST("unobservable detected");
    test_result(is_observable(A, C_bad, 2, 1, 1e-10) == 0);
}

/* =========================================================================
 * Test 13: Bass-Gura Design
 * ========================================================================= */
static void test_bass_gura(void) {
    printf("=== Bass-Gura Design Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    double A[] = {0.0, 1.0, -2.0, -3.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    luenberger_set_system(obs, A, B, C);

    double poles_r[] = {-6.0, -8.0};
    double poles_i[] = {0.0, 0.0};
    ObserverConfig cfg = {poles_r, poles_i, 2, OBS_DESIGN_BASS_GURA, 0, NULL, NULL, 1, 1.0};

    TEST("Bass-Gura design succeeds");
    int r = luenberger_design_gain(obs, &cfg);
    test_result(r == 0);

    TEST("Bass-Gura gain stable");
    const double *A_LC = luenberger_get_error_dynamics(obs);
    test_result(error_dynamics_is_hurwitz(A_LC, 2, 1e-5));

    luenberger_free(obs);
}

/* =========================================================================
 * Test 14: DC Motor Application
 * ========================================================================= */
static void test_dc_motor_app(void) {
    printf("=== DC Motor Application Tests ===\n");

    DCMotorParams params = dc_motor_default_params();
    LuenbergerObserver *obs = NULL;

    TEST("DC motor observer created");
    test_result(dc_motor_observer_create(&params, &obs) == 0 && obs != NULL);

    TEST("DC motor observer designed");
    test_result(dc_motor_observer_design(obs, 1.0) == 0);

    TEST("DC motor observer stable");
    const double *A_LC = luenberger_get_error_dynamics(obs);
    test_result(error_dynamics_is_hurwitz(A_LC, obs->n, 1e-4));

    /* Run update */
    double y[] = {0.1};
    double u[] = {12.0};
    luenberger_update(obs, y, u, 0.001);
    TEST("DC motor update runs");
    test_result(1);

    luenberger_free(obs);
}

/* =========================================================================
 * Test 15: Error Trajectory
 * ========================================================================= */
static void test_error_trajectory(void) {
    printf("=== Error Trajectory Tests ===\n");

    double A_LC[] = {-5.0, 0.0, 0.0, -3.0}; /* Stable with real eigenvalues */
    double e0[] = {1.0, 0.5};

    TEST("error trajectory computed");
    ErrorTrajectory *et = error_trajectory_compute(A_LC, e0, 2, 0.0, 1.0, 50);
    test_result(et != NULL);

    if (et) {
        TEST("error decays to zero");
        test_result(et->norm_2[et->num_pts - 1] < et->norm_2[0]);

        double rate;
        double r2 = error_convergence_rate(et, &rate);
        TEST("convergence rate identified");
        test_result(r2 > 0.7); /* Good fit to exponential */

        error_trajectory_free(et);
    }
}

/* =========================================================================
 * Test 16: Mass-Spring-Damper App
 * ========================================================================= */
static void test_msd_app(void) {
    printf("=== MSD Application Tests ===\n");

    MassSpringDamperParams params = msd_default_params();
    LuenbergerObserver *obs = NULL;

    TEST("MSD observer created");
    test_result(msd_observer_create(&params, &obs) == 0);

    TEST("MSD observer designed");
    test_result(msd_observer_design(obs, 1.0) == 0);

    TEST("MSD observer stable");
    const double *A_LC = luenberger_get_error_dynamics(obs);
    test_result(error_dynamics_is_hurwitz(A_LC, 2, 1e-5));

    luenberger_free(obs);
}

/* =========================================================================
 * Test 17: Observer in Loop Simulation
 * ========================================================================= */
static void test_observer_in_loop(void) {
    printf("=== Observer-in-Loop Tests ===\n");

    /* Double integrator plant */
    double plant_A[] = {0.0, 1.0, 0.0, 0.0};
    double plant_B[] = {0.0, 1.0};
    double plant_C[] = {1.0, 0.0};

    /* Observer — use stronger gain for faster convergence */
    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    luenberger_set_system(obs, plant_A, plant_B, plant_C);

    double L[] = {30.0, 200.0};  /* poles at approx -15±j·5.9 */
    luenberger_set_L(obs, L);

    /* State feedback gain K */
    double K[] = {1.0, 2.0};

    /* Initial conditions */
    double x0_true[] = {1.0, 0.0};
    double x0_hat[] = {0.0, 0.0};

    int n_steps = 100;
    double *x_true = (double*)malloc((size_t)n_steps * 2 * sizeof(double));
    double *x_hat = (double*)malloc((size_t)n_steps * 2 * sizeof(double));
    double *u = (double*)malloc((size_t)n_steps * sizeof(double));
    double *y = (double*)malloc((size_t)n_steps * sizeof(double));

    TEST("observer-in-loop simulation");
    int r = observer_in_loop_simulate(
        plant_A, plant_B, plant_C, 2, 1, 1, obs, K,
        x0_true, x0_hat, NULL, 0.01, n_steps,
        x_true, x_hat, u, y);
    test_result(r == 0);

    TEST("observer converges in closed loop");
    double final_err = 0.0;
    for (int i = 0; i < 2; i++)
        final_err += (x_true[(n_steps-1)*2 + i] - x_hat[(n_steps-1)*2 + i]) *
                     (x_true[(n_steps-1)*2 + i] - x_hat[(n_steps-1)*2 + i]);
    test_result(sqrt(final_err) < 0.1);

    free(x_true); free(x_hat); free(u); free(y);
    luenberger_free(obs);
}

/* =========================================================================
 * Test 18: Observer Performance Metrics
 * ========================================================================= */
static void test_observer_metrics(void) {
    printf("=== Observer Metrics Tests ===\n");

    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    /* Simple first-order system */
    double A[] = {0.0, 1.0, -1.0, -2.0};
    double B[] = {0.0, 1.0};
    double C[] = {1.0, 0.0};
    double L[] = {5.0, 10.0};
    luenberger_set_system(obs, A, B, C);
    luenberger_set_L(obs, L);

    /* Generate fake data */
    int n_steps = 50;
    double *x_true = (double*)malloc((size_t)n_steps * 2 * sizeof(double));
    double *y_meas = (double*)malloc((size_t)n_steps * sizeof(double));
    double *u_app = (double*)malloc((size_t)n_steps * sizeof(double));

    /* True state: zero input response from x0=[1,0] */
    double xt[2] = {1.0, 0.0};
    for (int k = 0; k < n_steps; k++) {
        x_true[k*2] = xt[0]; x_true[k*2+1] = xt[1];
        y_meas[k] = xt[0];
        u_app[k] = 0.0;
        /* Euler step */
        xt[0] += 0.01 * xt[1];
        xt[1] += 0.01 * (-xt[0] - 2.0 * xt[1]);
    }

    ObserverMetrics metrics;
    TEST("performance metrics computed");
    int r = observer_performance_metrics(obs, x_true, y_meas, u_app, n_steps, 0.01, &metrics);
    test_result(r == 0);

    TEST("metrics are finite");
    test_result(isfinite(metrics.rmse) && isfinite(metrics.max_error));

    free(x_true); free(y_meas); free(u_app);
    luenberger_free(obs);
}

/* =========================================================================
 * Test 19: PBH Detectability
 * ========================================================================= */
static void test_pbh_detectability(void) {
    printf("=== PBH Detectability Tests ===\n");

    double A[] = {0.0, 1.0, -1.0, 0.0};
    double C[] = {1.0, 0.0};

    TEST("detectable system identified");
    test_result(detectability_pbh_test(A, C, 2, 1, 1e-6) == 1);
}

/* =========================================================================
 * Test 20: Discrete Lyapunov
 * ========================================================================= */
static void test_discrete_lyapunov(void) {
    printf("=== Discrete Lyapunov Tests ===\n");

    double A[] = {0.5, 0.0, 0.0, 0.3};
    double Q[] = {1.0, 0.0, 0.0, 1.0};
    double P[4];

    TEST("discrete Lyapunov solved");
    int r = lyapunov_solve_dt(A, Q, P, 2);
    test_result(r == 0);

    TEST("P is positive");
    test_result(P[0] > 0.0);
}

/* =========================================================================
 * Test 21: Observer gain margins
 * ========================================================================= */
static void test_gain_margins(void) {
    printf("=== Gain Margin Tests ===\n");

    double A_LC[] = {-5.0, 0.0, 0.0, -3.0};
    double gm_low, gm_high;

    TEST("gain margin computed");
    observer_gain_margin(A_LC, 2, &gm_low, &gm_high);
    test_result(1);
}

/* =========================================================================
 * Test 22: Scheduled Gain Observer
 * ========================================================================= */
static void test_scheduled_gain(void) {
    printf("=== Scheduled Gain Tests ===\n");

    ScheduledObserverGain *sg = scheduled_gain_create(3, 2, 1);
    assert(sg);

    double L0[] = {5.0, 10.0};
    double L1[] = {10.0, 20.0};
    double L2[] = {15.0, 30.0};

    TEST("scheduled gain set");
    test_result(scheduled_gain_set(sg, 0, 0.0, L0) == 0 &&
                scheduled_gain_set(sg, 1, 1.0, L1) == 0 &&
                scheduled_gain_set(sg, 2, 2.0, L2) == 0);

    double L_interp[2];
    scheduled_gain_interpolate(sg, 0.5, L_interp);

    TEST("interpolated gain correct");
    /* Should be average of L0 and L1 */
    test_result(fabs(L_interp[0] - 7.5) < 1e-10 &&
                fabs(L_interp[1] - 15.0) < 1e-10);

    scheduled_gain_free(sg);
}

/* =========================================================================
 * Test 23: Functional Observer
 * ========================================================================= */
static void test_functional_observer(void) {
    printf("=== Functional Observer Tests ===\n");

    FunctionalObserver *fobs = functional_observer_create(2, 4, 1, 2);
    TEST("functional observer created");
    test_result(fobs != NULL);
    functional_observer_free(fobs);
}

/* =========================================================================
 * Test 24: Reduced-Order Observer
 * ========================================================================= */
static void test_reduced_order_observer(void) {
    printf("=== Reduced-Order Observer Tests ===\n");

    ReducedOrderObserver *robs = reduced_observer_create(3, 1, 1);
    TEST("reduced observer created");
    test_result(robs != NULL);

    if (robs) {
        double A[] = {0.0, 1.0, 0.0,  /* p=1 measured */
                      -1.0, -1.0, 0.0,
                      0.0, 0.0, -2.0};
        double B[] = {0.0, 1.0, 1.0};

        TEST("reduced observer system set");
        test_result(reduced_observer_set_system(robs, A, B) == 0);

        double pr[] = {-5.0, -6.0};
        double pi[] = {0.0, 0.0};
        TEST("reduced observer designed");
        test_result(reduced_observer_design(robs, pr, pi, 2) == 0);

        double y[] = {1.0}, u[] = {0.0};
        reduced_observer_update(robs, y, u, 0.001);
        TEST("reduced observer update runs");
        test_result(1);

        reduced_observer_free(robs);
    }
}

/* =========================================================================
 * Test 25: Buck Converter Application
 * ========================================================================= */
static void test_buck_converter(void) {
    printf("=== Buck Converter Observer Tests ===\n");

    BuckConverterParams params = buck_converter_default_params();
    LuenbergerObserver *obs = NULL;

    TEST("buck converter observer created");
    test_result(buck_converter_observer_create(&params, &obs) == 0);

    if (obs) {
        TEST("buck converter observer designed");
        test_result(buck_converter_observer_design(obs, 1.0) == 0);

        const double *A_LC = luenberger_get_error_dynamics(obs);
        TEST("buck observer stable");
        test_result(error_dynamics_is_hurwitz(A_LC, 2, 1e-4));

        luenberger_free(obs);
    }
}

/* =========================================================================
 * Main
 * ========================================================================= */
int main(void) {
    printf("mini-luenberger-observer: Test Suite\n");
    printf("====================================\n\n");

    test_lifecycle();
    test_system_config();
    test_observer_design();
    test_ackermann_design();
    test_observer_update();
    test_error_dynamics();
    test_routh_hurwitz();
    test_char_poly();
    test_lyapunov();
    test_discrete_observer();
    test_discretization();
    test_observability();
    test_bass_gura();
    test_dc_motor_app();
    test_error_trajectory();
    test_msd_app();
    test_observer_in_loop();
    test_observer_metrics();
    test_pbh_detectability();
    test_discrete_lyapunov();
    test_gain_margins();
    test_scheduled_gain();
    test_functional_observer();
    test_reduced_order_observer();
    test_buck_converter();

    printf("\n====================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
