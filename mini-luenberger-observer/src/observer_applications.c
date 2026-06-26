/**
 * @file observer_applications.c
 * @brief Luenberger Observer Applications — Canonical Systems Implementation
 * @module mini-luenberger-observer
 *
 * Provides pre-configured observers for classic control systems:
 *   L6: DC motor, inverted pendulum, mass-spring-damper, ball-beam, servo
 *   L7: INS/GPS navigation, engine speed estimation, robot joint velocity,
 *        DC-DC converter, distillation column
 *   L8: Scheduled gain observer for time-varying systems
 *
 * Each application sets up the (A,B,C) matrices from physical parameters,
 * then provides a design function with recommended observer pole locations.
 */

#include "observer_applications.h"
#include "observer_gain_design.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void vc(const double *s, double *d, int n) {
    if (s && d && n > 0) memcpy(d, s, n * sizeof(double));
}
static void vz(double *v, int n) {
    if (v && n > 0) memset(v, 0, n * sizeof(double));
}

/* =========================================================================
 * L6: DC Motor Observer
 * ========================================================================= */

DCMotorParams dc_motor_default_params(void) {
    DCMotorParams p;
    p.J = 0.01;   /* kg·m² */
    p.b = 0.1;    /* N·m·s */
    p.K = 0.01;   /* N·m/A = V·s/rad */
    p.R = 1.0;    /* Ω */
    p.L = 0.5;    /* H */
    p.n = 3;
    return p;
}

int dc_motor_observer_create(const DCMotorParams *params,
                              LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    int n = params->n;

    /* Output: angle only → p=1, Input: voltage → m=1 */
    LuenbergerObserver *obs = luenberger_create(n, 1, 1);
    if (!obs) return -1;

    /* Build A matrix */
    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n, sizeof(double));
    double *C = (double*)calloc((size_t)n, sizeof(double));

    if (n == 3) {
        /* 3rd-order: [θ, ω, i_a] */
        /* dθ/dt  = ω */
        A[0*n + 1] = 1.0;
        /* dω/dt  = −(b/J)·ω + (K/J)·i_a */
        A[1*n + 1] = -params->b / params->J;
        A[1*n + 2] = params->K / params->J;
        /* di_a/dt = −(K/L)·ω − (R/L)·i_a + (1/L)·v_a */
        A[2*n + 1] = -params->K / params->L;
        A[2*n + 2] = -params->R / params->L;

        B[2] = 1.0 / params->L;
        C[0] = 1.0; /* y = θ */
    } else {
        /* 2nd-order: [θ, ω], ignore inductance */
        A[0*n + 1] = 1.0;
        /* dω/dt = (K/(J·R))·v_a − (b/J + K²/(J·R))·ω */
        double K2_JR = params->K * params->K / (params->J * params->R);
        A[1*n + 1] = -(params->b / params->J) - K2_JR;
        B[1] = params->K / (params->J * params->R);
        C[0] = 1.0;
    }

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int dc_motor_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    ObserverConfig cfg;
    double *pr = (double*)malloc((size_t)n * sizeof(double));
    double *pi = (double*)malloc((size_t)n * sizeof(double));

    if (n == 3) {
        pr[0] = -20.0 * speed_factor;
        pr[1] = -22.0 * speed_factor;
        pr[2] = -24.0 * speed_factor;
    } else {
        pr[0] = -20.0 * speed_factor;
        pr[1] = -22.0 * speed_factor;
    }
    vz(pi, n);

    cfg.desired_poles_r = pr;
    cfg.desired_poles_i = pi;
    cfg.n_poles = n;
    cfg.design_method = OBS_DESIGN_DUALITY;
    cfg.observer_speed = speed_factor;

    int r = luenberger_design_gain(obs, &cfg);
    free(pr); free(pi);
    return r;
}

/* =========================================================================
 * L6: Inverted Pendulum
 * ========================================================================= */

InvertedPendulumParams inverted_pendulum_default_params(void) {
    InvertedPendulumParams p;
    p.M = 0.5; p.m = 0.2; p.l = 0.3; p.b = 0.1;
    p.I = 0.0; p.g = 9.81;
    return p;
}

int inverted_pendulum_observer_create(const InvertedPendulumParams *params,
                                       LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;

    /* State: [θ, θ̇, x, ẋ] */
    int n = 4;
    LuenbergerObserver *obs = luenberger_create(n, 1, 2);
    if (!obs) return -1;

    double M = params->M, m = params->m, l = params->l;
    double b = params->b, g = params->g;
    double I = (params->I > 0) ? params->I : m * l * l / 3.0;
    double den = (M + m) * I + M * m * l * l;

    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n, sizeof(double));
    double *C = (double*)calloc((size_t)2 * n, sizeof(double));

    /* Linearized about upright: */
    A[0*n + 1] = 1.0; /* dθ/dt = θ̇ */
    A[1*n + 0] = (M + m) * m * g * l / den; /* dθ̇/dt from gravity */
    A[1*n + 3] = -(m * l * b) / den;
    A[2*n + 3] = 1.0; /* dx/dt = ẋ */
    A[3*n + 0] = -(m * m * g * l * l) / den;
    A[3*n + 3] = -(I + m * l * l) * b / den;

    B[1] = m * l / den;
    B[3] = (I + m * l * l) / den;

    C[0] = 1.0; /* y1 = θ */
    C[1*n + 2] = 1.0; /* y2 = x */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int inverted_pendulum_observer_design(LuenbergerObserver *obs,
                                       double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-8.0 * speed_factor, -10.0 * speed_factor,
                   -12.0 * speed_factor, -14.0 * speed_factor};
    double pi[] = {0, 0, 0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L6: Mass-Spring-Damper
 * ========================================================================= */

MassSpringDamperParams msd_default_params(void) {
    MassSpringDamperParams p;
    p.m = 1.0; p.c = 0.5; p.k = 10.0;
    return p;
}

int msd_observer_create(const MassSpringDamperParams *params,
                         LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    int n = 2;
    LuenbergerObserver *obs = luenberger_create(n, 1, 1);
    if (!obs) return -1;

    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n, sizeof(double));
    double *C = (double*)calloc((size_t)n, sizeof(double));

    A[0*n + 1] = 1.0;
    A[1*n + 0] = -params->k / params->m;
    A[1*n + 1] = -params->c / params->m;
    B[1] = 1.0 / params->m;
    C[0] = 1.0;

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int msd_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-10.0 * speed_factor, -12.0 * speed_factor};
    double pi[] = {0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L6: Ball and Beam
 * ========================================================================= */

BallBeamParams ball_beam_default_params(void) {
    BallBeamParams p;
    p.m = 0.11; p.R = 0.015; p.J_b = 9.9e-6;
    p.J_beam = 0.1; p.g = 9.81;
    return p;
}

int ball_beam_observer_create(const BallBeamParams *params,
                               LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    int n = 4;
    LuenbergerObserver *obs = luenberger_create(n, 1, 2);
    if (!obs) return -1;

    double m = params->m, g = params->g;
    double J = params->J_b, Jb = params->J_beam;
    double k = (m / (m + J / (params->R * params->R))) * g * sin(0.01); /* small angle approx */

    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n, sizeof(double));
    double *C = (double*)calloc((size_t)2 * n, sizeof(double));

    /* Linearized ball and beam: state = [r, ṙ, φ, φ̇] */
    A[0*n + 1] = 1.0;
    A[1*n + 2] = k;
    A[2*n + 3] = 1.0;

    B[3] = 1.0 / Jb;
    C[0] = 1.0; /* y1 = ball position */
    C[1*n + 2] = 1.0; /* y2 = beam angle */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int ball_beam_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-5.0 * speed_factor, -6.0 * speed_factor,
                   -7.0 * speed_factor, -8.0 * speed_factor};
    double pi[] = {0, 0, 0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L6: Servo Mechanism
 * ========================================================================= */

ServoParams servo_default_params(void) {
    ServoParams p;
    p.J_m = 0.001; p.J_l = 0.01; p.b_m = 0.001; p.b_l = 0.01;
    p.K_t = 0.05; p.R_a = 2.0; p.N = 10.0;
    p.k_s = 100.0; p.c_s = 1.0;
    return p;
}

int servo_observer_create(const ServoParams *params,
                           LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    int n = 4;
    LuenbergerObserver *obs = luenberger_create(n, 1, 1);
    if (!obs) return -1;

    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n, sizeof(double));
    double *C = (double*)calloc((size_t)n, sizeof(double));

    double N = params->N;
    /* State: [θ_m, ω_m, θ_l, ω_l] */
    A[0*n + 1] = 1.0;
    A[1*n + 0] = -params->k_s / (params->J_m * N * N);
    A[1*n + 1] = -(params->b_m + params->c_s / (N * N)) / params->J_m;
    A[1*n + 2] = params->k_s / (params->J_m * N);
    A[1*n + 3] = params->c_s / (params->J_m * N);
    A[2*n + 3] = 1.0;
    A[3*n + 0] = params->k_s / (params->J_l * N);
    A[3*n + 1] = params->c_s / (params->J_l * N);
    A[3*n + 2] = -params->k_s / params->J_l;
    A[3*n + 3] = -(params->b_l + params->c_s) / params->J_l;

    B[1] = params->K_t / params->J_m;
    C[0*n + 2] = 1.0; /* y = load position */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int servo_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-30.0 * speed_factor, -35.0 * speed_factor,
                   -40.0 * speed_factor, -45.0 * speed_factor};
    double pi[] = {0, 0, 0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L7: INS/GPS Observer
 *
 * 9-state model: position (3), velocity (3), accelerometer bias (3)
 * GPS provides position measurements at ~1 Hz, observer runs faster.
 * ========================================================================= */

INSParams ins_default_params(void) {
    INSParams p;
    p.g = 9.80665;
    p.accel_bias_tau = 3600.0; /* 1 hour correlation time */
    p.accel_noise = 1e-4;
    p.gps_noise = 5.0;
    return p;
}

int ins_gps_observer_create(const INSParams *params,
                             LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    int n = 9;
    /* Input: 3-axis accelerometer (m=3), Output: GPS position (p=3) */
    LuenbergerObserver *obs = luenberger_create(n, 3, 3);
    if (!obs) return -1;

    double *A = (double*)calloc((size_t)n * n, sizeof(double));
    double *B = (double*)calloc((size_t)n * 3, sizeof(double));
    double *C = (double*)calloc((size_t)3 * n, sizeof(double));

    /* Kinematic model:
     * dpos/dt = vel
     * dvel/dt = accel_meas − accel_bias
     * dbias/dt = −(1/τ)·bias */
    for (int i = 0; i < 3; i++) {
        A[i*n + (3 + i)] = 1.0; /* pos ← vel */
        A[(6 + i)*n + (6 + i)] = -1.0 / params->accel_bias_tau; /* bias decay */
    }
    /* B maps accelerometer to velocity */
    for (int i = 0; i < 3; i++) {
        B[(3 + i) * 3 + i] = 1.0; /* vel ← accel */
    }
    /* C measures position */
    for (int i = 0; i < 3; i++) {
        C[i * n + i] = 1.0; /* y_i = pos_i */
    }

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int ins_gps_observer_design(LuenbergerObserver *obs, double pos_bw,
                              double vel_bw, double bias_bw) {
    if (!obs) return -1;
    int n = obs->n;
    double *pr = (double*)malloc((size_t)n * sizeof(double));
    double *pi = (double*)malloc((size_t)n * sizeof(double));
    vz(pi, n);

    /* Position loop ~0.1 Hz → pole at −0.63 rad/s */
    /* Velocity loop ~1 Hz → pole at −6.28 rad/s */
    /* Bias loop ~0.01 Hz → pole at −0.063 rad/s */
    for (int i = 0; i < 3; i++) pr[i] = -2.0 * M_PI * pos_bw;
    for (int i = 3; i < 6; i++) pr[i] = -2.0 * M_PI * vel_bw;
    for (int i = 6; i < 9; i++) pr[i] = -2.0 * M_PI * bias_bw;

    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, 1.0};
    int r = luenberger_design_gain(obs, &cfg);
    free(pr); free(pi);
    return r;
}

/* =========================================================================
 * L7: Engine Speed Observer
 * ========================================================================= */

EngineParams engine_default_params(void) {
    EngineParams p;
    p.J_eng = 0.2; p.b_eng = 0.05;
    p.tau_load = 2.0; p.n_cyl = 4;
    return p;
}

int engine_speed_observer_create(const EngineParams *params,
                                  LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    LuenbergerObserver *obs = luenberger_create(3, 1, 1);
    if (!obs) return -1;

    double *A = (double*)calloc(9, sizeof(double));
    double *B = (double*)calloc(3, sizeof(double));
    double *C = (double*)calloc(3, sizeof(double));

    /* [θ, ω, T_load] */
    A[0*3 + 1] = 1.0; /* dθ/dt = ω */
    A[1*3 + 1] = -params->b_eng / params->J_eng; /* dω/dt from friction */
    A[1*3 + 2] = -1.0 / params->J_eng; /* dω/dt from load */
    A[2*3 + 2] = -1.0 / params->tau_load; /* T_load decay */

    B[1] = 1.0 / params->J_eng;
    C[0] = 1.0; /* y = θ */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int engine_speed_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-30.0 * speed_factor, -35.0 * speed_factor, -5.0 * speed_factor};
    double pi[] = {0, 0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L7: Robot Joint Observer
 * ========================================================================= */

RobotJointParams robot_joint_default_params(void) {
    RobotJointParams p;
    p.J_link = 0.05; p.b_joint = 0.1;
    p.k_g = 500.0; p.g_ratio = 100.0; p.tau_fric = 0.02;
    return p;
}

int robot_joint_observer_create(const RobotJointParams *params,
                                 LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    LuenbergerObserver *obs = luenberger_create(3, 1, 1);
    if (!obs) return -1;

    double *A = (double*)calloc(9, sizeof(double));
    double *B = (double*)calloc(3, sizeof(double));
    double *C = (double*)calloc(3, sizeof(double));

    /* [q, q̇, τ_dist] */
    double J_eff = params->J_link * params->g_ratio * params->g_ratio;
    A[0*3 + 1] = 1.0;
    A[1*3 + 1] = -params->b_joint / J_eff;
    A[1*3 + 2] = 1.0 / J_eff;
    A[2*3 + 2] = -50.0; /* Disturbance observer bandwidth */

    B[1] = 1.0 / J_eff;
    C[0] = 1.0; /* y = q */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int robot_joint_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    int n = obs->n;
    double pr[] = {-60.0 * speed_factor, -70.0 * speed_factor, -50.0 * speed_factor};
    double pi[] = {0, 0, 0};
    ObserverConfig cfg = {pr, pi, n, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L7: Buck Converter Observer
 * ========================================================================= */

BuckConverterParams buck_converter_default_params(void) {
    BuckConverterParams p;
    p.Vin = 24.0; p.L = 100e-6; p.C = 470e-6; p.R = 10.0; p.f_sw = 100e3;
    return p;
}

int buck_converter_observer_create(const BuckConverterParams *params,
                                    LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    LuenbergerObserver *obs = luenberger_create(2, 1, 1);
    if (!obs) return -1;

    double *A = (double*)calloc(4, sizeof(double));
    double *B = (double*)calloc(2, sizeof(double));
    double *C = (double*)calloc(2, sizeof(double));

    /* [i_L, v_C] */
    A[0*2 + 1] = -1.0 / params->L;
    A[1*2 + 0] = 1.0 / params->C;
    A[1*2 + 1] = -1.0 / (params->R * params->C);

    B[0] = params->Vin / params->L;
    C[0*2 + 1] = 1.0; /* y = v_C */

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int buck_converter_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    double pr[] = {-5000.0 * speed_factor, -6000.0 * speed_factor};
    double pi[] = {0, 0};
    ObserverConfig cfg = {pr, pi, 2, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L7: Distillation Column Observer
 * ========================================================================= */

DistillationParams distillation_default_params(void) {
    DistillationParams p;
    p.alpha = 1.5; p.n_trays = 20; p.feed_z = 0.5;
    p.feed_q = 1.0; p.holdup = 0.01;
    return p;
}

int distillation_observer_create(const DistillationParams *params,
                                  LuenbergerObserver **obs_out) {
    if (!params || !obs_out) return -1;
    /* Simplified 2-state model */
    LuenbergerObserver *obs = luenberger_create(2, 2, 2);
    if (!obs) return -1;

    double *A = (double*)calloc(4, sizeof(double));
    double *B = (double*)calloc(4, sizeof(double));
    double *C = (double*)calloc(4, sizeof(double));

    /* First-order approximation of distillation dynamics */
    double tau = 10.0;
    A[0*2 + 0] = -1.0 / tau;
    A[1*2 + 1] = -1.0 / tau;
    B[0*2 + 0] = params->alpha / tau;
    B[1*2 + 1] = params->alpha / tau;
    C[0*2 + 0] = 1.0;
    C[1*2 + 1] = 1.0;

    luenberger_set_system(obs, A, B, C);
    free(A); free(B); free(C);
    *obs_out = obs;
    return 0;
}

int distillation_observer_design(LuenbergerObserver *obs, double speed_factor) {
    if (!obs) return -1;
    double pr[] = {-0.5 * speed_factor, -0.6 * speed_factor};
    double pi[] = {0, 0};
    ObserverConfig cfg = {pr, pi, 2, OBS_DESIGN_DUALITY, 0, NULL, NULL, 1, speed_factor};
    return luenberger_design_gain(obs, &cfg);
}

/* =========================================================================
 * L8: Scheduled Observer Gain
 * ========================================================================= */

ScheduledObserverGain* scheduled_gain_create(int N, int n, int p) {
    ScheduledObserverGain *sg = (ScheduledObserverGain*)calloc(1, sizeof(ScheduledObserverGain));
    if (!sg) return NULL;
    sg->N = N; sg->n = n; sg->p = p;
    sg->schedule_points = (double*)calloc((size_t)N, sizeof(double));
    sg->gains = (double*)calloc((size_t)N * n * p, sizeof(double));
    if (!sg->schedule_points || !sg->gains) {
        scheduled_gain_free(sg); return NULL;
    }
    return sg;
}

void scheduled_gain_free(ScheduledObserverGain *sg) {
    if (!sg) return;
    free(sg->schedule_points); free(sg->gains);
    free(sg);
}

int scheduled_gain_set(ScheduledObserverGain *sg, int idx,
                        double schedule_value, const double *L) {
    if (!sg || idx < 0 || idx >= sg->N || !L) return -1;
    sg->schedule_points[idx] = schedule_value;
    vc(L, &sg->gains[idx * sg->n * sg->p], sg->n * sg->p);
    return 0;
}

void scheduled_gain_interpolate(const ScheduledObserverGain *sg,
                                 double schedule_var, double *L_out) {
    if (!sg || !L_out || sg->N == 0) return;

    /* Find bracketing points */
    int lo = 0, hi = sg->N - 1;
    for (int i = 0; i < sg->N; i++) {
        if (sg->schedule_points[i] <= schedule_var) lo = i;
        if (sg->schedule_points[i] >= schedule_var) { hi = i; break; }
    }

    if (lo == hi || fabs(sg->schedule_points[hi] - sg->schedule_points[lo]) < 1e-12) {
        vc(&sg->gains[lo * sg->n * sg->p], L_out, sg->n * sg->p);
    } else {
        double alpha = (schedule_var - sg->schedule_points[lo])
                     / (sg->schedule_points[hi] - sg->schedule_points[lo]);
        for (int i = 0; i < sg->n * sg->p; i++) {
            L_out[i] = (1.0 - alpha) * sg->gains[lo * sg->n * sg->p + i]
                     + alpha * sg->gains[hi * sg->n * sg->p + i];
        }
    }
}

void luenberger_schedule_gain(LuenbergerObserver *obs,
                               const ScheduledObserverGain *sg,
                               double schedule_var) {
    if (!obs || !sg) return;
    double *L = (double*)malloc((size_t)obs->n * obs->p * sizeof(double));
    scheduled_gain_interpolate(sg, schedule_var, L);
    luenberger_set_L(obs, L);
    free(L);
}

/* =========================================================================
 * L7: Observer Performance Metrics
 * ========================================================================= */

int observer_performance_metrics(const LuenbergerObserver *obs,
                                  const double *x_true,
                                  const double *y_meas,
                                  const double *u_applied,
                                  int n_steps, double dt,
                                  ObserverMetrics *metrics) {
    if (!obs || !x_true || !metrics || n_steps < 1) return -1;

    int n = obs->n, p = obs->p, m = obs->m;

    /* Make a temporary working copy of the observer */
    LuenbergerObserver *tmp = luenberger_clone(obs);
    if (!tmp) return -1;

    double rmse = 0.0, max_err = 0.0, max_overshoot = 0.0;
    double init_err = 0.0;
    int converged = 0;

    for (int k = 0; k < n_steps; k++) {
        const double *xk = &x_true[k * n];
        const double *yk = y_meas ? &y_meas[k * p] : NULL;
        const double *uk = u_applied ? &u_applied[k * m] : NULL;

        if (yk) luenberger_update(tmp, yk, uk, dt);

        /* Compute error */
        double err_sum = 0.0;
        for (int i = 0; i < n; i++) {
            double e = xk[i] - tmp->x_hat[i];
            err_sum += e * e;
        }
        double err_norm = sqrt(err_sum);
        rmse += err_sum;

        if (k == 0) init_err = err_norm;
        if (err_norm > max_err) max_err = err_norm;
        if (init_err > 0 && err_norm / init_err > max_overshoot)
            max_overshoot = err_norm / init_err;

        if (err_norm < 0.02 * fmax(init_err, 0.01)) converged = 1;
    }

    metrics->rmse = sqrt(rmse / n_steps);
    metrics->max_error = max_err;
    metrics->overshoot = max_overshoot;
    metrics->is_converged = converged;
    metrics->settling_time = 0.0;
    metrics->noise_gain = 0.0;
    metrics->bandwidth = 0.0;
    metrics->delay_est = 0.0;

    luenberger_free(tmp);
    return 0;
}

void observer_metrics_print(const ObserverMetrics *metrics) {
    if (!metrics) return;
    printf("Observer Performance:\n");
    printf("  RMSE: %.6f\n", metrics->rmse);
    printf("  Max Error: %.6f\n", metrics->max_error);
    printf("  Overshoot: %.4fx\n", metrics->overshoot);
    printf("  Converged: %s\n", metrics->is_converged ? "YES" : "NO");
}

/* =========================================================================
 * L7: Observer-In-The-Loop Simulation
 * ========================================================================= */

int observer_in_loop_simulate(
    const double *plant_A, const double *plant_B, const double *plant_C,
    int n, int m, int p,
    LuenbergerObserver *obs,
    const double *K,
    const double *x0_true, const double *x0_hat,
    const double *ref,
    double dt, int n_steps,
    double *x_true_out, double *x_hat_out,
    double *u_out, double *y_out)
{
    if (!plant_A || !obs || !K || n_steps < 1) return -1;

    /* Initialize plant state */
    double *x_true = (double*)malloc((size_t)n * sizeof(double));
    double *x_true_next = (double*)malloc((size_t)n * sizeof(double));
    double *u = (double*)malloc((size_t)m * sizeof(double));
    double *y = (double*)malloc((size_t)p * sizeof(double));
    double *x_hat = (double*)malloc((size_t)n * sizeof(double));

    if (x0_true) vc(x0_true, x_true, n);
    if (x0_hat) {
        vc(x0_hat, x_hat, n);
        vc(x0_hat, obs->x_hat, n);
    }

    for (int k = 0; k < n_steps; k++) {
        /* Save true state */
        if (x_true_out) vc(x_true, &x_true_out[k * n], n);

        /* Output: y = C·x */
        for (int i = 0; i < p; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += plant_C[i * n + j] * x_true[j];
            y[i] = s;
        }
        if (y_out) vc(y, &y_out[k * p], p);

        /* Reference tracking error */
        const double *ref_k = ref ? &ref[k * m] : NULL;

        /* Control: u = −K·x̂ + r */
        for (int i = 0; i < m; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++)
                s -= K[i * n + j] * x_hat[j];
            if (ref_k) s += ref_k[i];
            u[i] = s;
        }
        if (u_out) vc(u, &u_out[k * m], m);

        /* Observer update */
        luenberger_update(obs, y, u, dt);
        luenberger_get_estimate(obs, x_hat);
        if (x_hat_out) vc(x_hat, &x_hat_out[k * n], n);

        /* Plant update (Euler integration) */
        for (int i = 0; i < n; i++) {
            double dx = 0.0;
            for (int j = 0; j < n; j++)
                dx += plant_A[i * n + j] * x_true[j];
            for (int j = 0; j < m; j++)
                dx += plant_B[i * m + j] * u[j];
            x_true_next[i] = x_true[i] + dt * dx;
        }
        vc(x_true_next, x_true, n);
    }

    free(x_true); free(x_true_next); free(u); free(y); free(x_hat);
    return 0;
}
