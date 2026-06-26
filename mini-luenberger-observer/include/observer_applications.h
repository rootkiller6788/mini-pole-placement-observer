/**
 * @file observer_applications.h
 * @brief Luenberger Observer Applications — Canonical Systems and Industry Use Cases
 * @module mini-luenberger-observer
 *
 * This module provides pre-configured observers for classic control systems.
 * Each system has known dynamics (A, B, C) and recommended observer pole
 * locations based on engineering practice.
 *
 * Knowledge coverage:
 *   L6: DC motor observer, inverted pendulum observer, ball-and-beam observer,
 *        mass-spring-damper observer, servo mechanism observer
 *   L7: Aerospace navigation (INS aiding), automotive engine estimation,
 *        robotics joint velocity estimation, power electronics observer,
 *        process control distillation column observer
 *   L8: Time-varying observer for LTV systems, adaptive observer gain scheduling
 *
 * References:
 *   Ogata (2010) Ch.12 — Observer design examples
 *   Franklin et al. (2010) — Digital Control examples
 *   Grewal & Andrews, "Kalman Filtering" (2015) — INS/GPS integration
 *   Isermann, "Mechatronic Systems" (2005) — Automotive observers
 *   Siciliano et al., "Robotics" (2009) — Robot joint observers
 */

#ifndef OBSERVER_APPLICATIONS_H
#define OBSERVER_APPLICATIONS_H

#include "luenberger_observer.h"
#include "observer_gain_design.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L6: Canonical System Models — Standard plant parameters
 * ========================================================================= */

/**
 * @brief DC Motor Model — armature-controlled.
 *
 * State: x = [θ (angle), ω (angular velocity), i_a (armature current)]
 * Input: u = v_a (armature voltage)
 * Output: y = θ (angle measurement) or y = [θ, ω]
 *
 * Parameters:
 *   J  — rotor inertia (kg·m²)
 *   b  — viscous friction (N·m·s)
 *   K  — torque/back-EMF constant (N·m/A = V·s/rad)
 *   R  — armature resistance (Ω)
 *   L  — armature inductance (H)
 *
 * Continuous-time state-space:
 *   dθ/dt  = ω
 *   dω/dt  = −(b/J)·ω + (K/J)·i_a
 *   di_a/dt = −(K/L)·ω − (R/L)·i_a + (1/L)·v_a
 */
typedef struct {
    double J, b, K, R, L;  /**< Physical parameters */
    int    n;              /**< 3 = full 3rd-order, 2 = reduced (ignore inductance) */
} DCMotorParams;

/**
 * @brief Create a DC motor observer.
 *
 * For angle-only measurement (y = θ), the observer estimates ω and i_a.
 * Typical observer poles: 3-5× faster than controller poles.
 *
 * @param params  motor parameters
 * @param obs_out output: allocated and configured LuenbergerObserver
 * @return 0 on success
 */
int dc_motor_observer_create(const DCMotorParams *params,
                              LuenbergerObserver **obs_out);

/**
 * @brief Design the DC motor observer with recommended poles.
 *
 * Recommended: place observer poles at −20, −22, −24 rad/s for typical
 * small DC motor with controller bandwidth ~5 rad/s.
 *
 * @param obs     configured observer (from dc_motor_observer_create)
 * @param speed_factor  multiplier on default speed (1.0 = standard)
 * @return 0 on success
 */
int dc_motor_observer_design(LuenbergerObserver *obs, double speed_factor);

/**
 * @brief Define default DC motor parameters for a typical small motor.
 * Example: Maxon RE25-like parameters.
 */
DCMotorParams dc_motor_default_params(void);

/* =========================================================================
 * L6: Inverted Pendulum
 *
 * State: x = [θ (pendulum angle), θ̇ (angular velocity),
 *             x_c (cart position), ẋ_c (cart velocity)]
 * Input: u = F (force on cart)
 * Output: y = [θ, x_c] (angle + position measurement)
 *
 * Linearized about upright equilibrium (θ = 0).
 * ========================================================================= */

typedef struct {
    double M;     /**< Cart mass (kg) */
    double m;     /**< Pendulum mass (kg) */
    double l;     /**< Pendulum length to COM (m) */
    double b;     /**< Cart friction (N·s/m) */
    double I;     /**< Pendulum inertia (kg·m²), or 0 for point-mass */
    double g;     /**< Gravity (m/s²), default 9.81 */
} InvertedPendulumParams;

/**
 * @brief Create an inverted pendulum observer.
 * @param params   pendulum physical parameters
 * @param obs_out  output: configured observer
 * @return 0 on success
 */
int inverted_pendulum_observer_create(const InvertedPendulumParams *params,
                                       LuenbergerObserver **obs_out);

/**
 * @brief Design with recommended observer poles.
 * Typical: −8, −10, −12, −14 rad/s for pendulum stabilization.
 */
int inverted_pendulum_observer_design(LuenbergerObserver *obs,
                                       double speed_factor);

InvertedPendulumParams inverted_pendulum_default_params(void);

/* =========================================================================
 * L6: Mass-Spring-Damper System
 *
 * State: x = [position, velocity]
 * Input: u = force
 * Output: y = position (single measurement)
 *
 * Observer must estimate velocity from position measurements.
 * Classic second-order observer example.
 * ========================================================================= */

typedef struct {
    double m;     /**< Mass (kg) */
    double c;     /**< Damping coefficient (N·s/m) */
    double k;     /**< Spring constant (N/m) */
} MassSpringDamperParams;

int msd_observer_create(const MassSpringDamperParams *params,
                         LuenbergerObserver **obs_out);
int msd_observer_design(LuenbergerObserver *obs, double speed_factor);
MassSpringDamperParams msd_default_params(void);

/* =========================================================================
 * L6: Ball and Beam System
 *
 * State: x = [ball_position, ball_velocity, beam_angle, beam_angular_velocity]
 * Input: u = motor torque
 * Output: y = [ball_position, beam_angle]
 * ========================================================================= */

typedef struct {
    double m;     /**< Ball mass (kg) */
    double R;     /**< Ball radius (m) */
    double J_b;   /**< Ball inertia (kg·m²) */
    double J_beam;/**< Beam inertia (kg·m²) */
    double g;     /**< Gravity (m/s²) */
} BallBeamParams;

int ball_beam_observer_create(const BallBeamParams *params,
                               LuenbergerObserver **obs_out);
int ball_beam_observer_design(LuenbergerObserver *obs, double speed_factor);
BallBeamParams ball_beam_default_params(void);

/* =========================================================================
 * L6: Servo Mechanism
 *
 * Position servo with gearbox. State includes motor position, velocity,
 * and load position with shaft compliance.
 *
 * State: x = [θ_m, ω_m, θ_l, ω_l]  (motor angle, motor speed, load angle, load speed)
 * Input: u = v_a (motor voltage)
 * Output: y = θ_l (load position, encoder on output shaft)
 * ========================================================================= */

typedef struct {
    double J_m;   /**< Motor inertia (kg·m²) */
    double J_l;   /**< Load inertia (kg·m²) */
    double b_m;   /**< Motor damping (N·m·s) */
    double b_l;   /**< Load damping (N·m·s) */
    double K_t;   /**< Torque constant (N·m/A) */
    double R_a;   /**< Armature resistance (Ω) */
    double N;     /**< Gear ratio (N:1, N > 1) */
    double k_s;   /**< Shaft stiffness (N·m/rad) */
    double c_s;   /**< Shaft damping (N·m·s/rad) */
} ServoParams;

int servo_observer_create(const ServoParams *params,
                           LuenbergerObserver **obs_out);
int servo_observer_design(LuenbergerObserver *obs, double speed_factor);
ServoParams servo_default_params(void);

/* =========================================================================
 * L7: Aerospace — INS/GPS Position-Velocity Observer
 *
 * Inertial Navigation System (INS) aided by GPS uses an observer
 * to estimate position, velocity, and sensor biases.
 *
 * State: x = [pos_x, pos_y, pos_z, vel_x, vel_y, vel_z,
 *             accel_bias_x, accel_bias_y, accel_bias_z]
 *         (9-state INS error model)
 * Input: u = [accel_x, accel_y, accel_z] (specific force from IMU)
 * Output: y = [pos_x, pos_y, pos_z] (GPS position)
 *
 * The observer estimates velocity and accelerometer bias from position
 * measurements — this is exactly a Luenberger observer structure.
 * ========================================================================= */

typedef struct {
    double g;             /**< Gravity (m/s²), default 9.80665 */
    double accel_bias_tau;/**< Accelerometer bias correlation time (s) */
    double accel_noise;   /**< Accelerometer noise density (m/s²/√Hz) */
    double gps_noise;     /**< GPS position noise std (m) */
} INSParams;

/**
 * @brief Create 9-state INS/GPS Luenberger observer.
 *
 * A matrix encodes the kinematic model:
 *   dpos/dt = vel
 *   dvel/dt = accel_meas − accel_bias
 *   dbias/dt = −(1/τ)·bias  (Gauss-Markov bias model)
 */
int ins_gps_observer_create(const INSParams *params,
                             LuenbergerObserver **obs_out);

/**
 * @brief Design INS/GPS observer with appropriate bandwidth.
 * Typical: position loop ~0.1 Hz, velocity loop ~1 Hz, bias loop ~0.01 Hz.
 */
int ins_gps_observer_design(LuenbergerObserver *obs, double pos_bw,
                              double vel_bw, double bias_bw);

INSParams ins_default_params(void);

/* =========================================================================
 * L7: Automotive — Engine Speed Observer
 *
 * Estimates engine crankshaft speed and load torque from
 * discrete encoder pulses (angular position measurements).
 *
 * State: x = [θ, ω, T_load]  (angle, speed, load torque disturbance)
 * Input: u = T_eng (engine torque, from fuel command)
 * Output: y = θ (angle, from crank position sensor)
 * ========================================================================= */

typedef struct {
    double J_eng;     /**< Engine + flywheel inertia (kg·m²) */
    double b_eng;     /**< Engine friction (N·m·s/rad) */
    double tau_load;  /**< Load torque time constant (s) */
    int    n_cyl;     /**< Number of cylinders (for event-based sampling) */
} EngineParams;

int engine_speed_observer_create(const EngineParams *params,
                                  LuenbergerObserver **obs_out);
int engine_speed_observer_design(LuenbergerObserver *obs,
                                  double speed_factor);
EngineParams engine_default_params(void);

/* =========================================================================
 * L7: Robotics — Joint Velocity Observer
 *
 * Robot joints typically have position encoders only. A Luenberger
 * observer estimates joint velocity for damping injection in
 * computed-torque and impedance controllers.
 *
 * State: x = [q, q̇, τ_dist]  (joint angle, velocity, disturbance torque)
 * Input: u = τ_cmd (commanded joint torque)
 * Output: y = q (joint angle from encoder)
 * ========================================================================= */

typedef struct {
    double J_link;   /**< Link inertia at joint (kg·m²) */
    double b_joint;  /**< Joint viscous friction (N·m·s/rad) */
    double k_g;      /**< Gear stiffness (N·m/rad) */
    double g_ratio;  /**< Gear ratio */
    double tau_fric; /**< Coulomb friction (N·m) */
} RobotJointParams;

int robot_joint_observer_create(const RobotJointParams *params,
                                 LuenbergerObserver **obs_out);
int robot_joint_observer_design(LuenbergerObserver *obs,
                                 double speed_factor);
RobotJointParams robot_joint_default_params(void);

/* =========================================================================
 * L7: Power Electronics — DC-DC Converter Observer
 *
 * Buck converter state estimation from output voltage measurement.
 * State: x = [i_L, v_C] (inductor current, capacitor voltage)
 * Input: u = duty cycle d ∈ [0,1]
 * Output: y = v_C (output voltage)
 * ========================================================================= */

typedef struct {
    double Vin;    /**< Input voltage (V) */
    double L;      /**< Inductance (H) */
    double C;      /**< Capacitance (F) */
    double R;      /**< Load resistance (Ω) */
    double f_sw;   /**< Switching frequency (Hz) */
} BuckConverterParams;

int buck_converter_observer_create(const BuckConverterParams *params,
                                    LuenbergerObserver **obs_out);
int buck_converter_observer_design(LuenbergerObserver *obs,
                                    double speed_factor);
BuckConverterParams buck_converter_default_params(void);

/* =========================================================================
 * L7: Process Control — Distillation Column Composition Observer
 *
 * Infers product compositions from tray temperature measurements.
 * Reduced model with tray-to-tray dynamics simplified to
 * low-order state-space form.
 *
 * State: x = [x_D, x_B] (distillate and bottoms composition)
 * Input: u = [R, V] (reflux and boilup)
 * Output: y = [T_top, T_bottom] (tray temperatures)
 * ========================================================================= */

typedef struct {
    double alpha;      /**< Relative volatility */
    int    n_trays;    /**< Number of theoretical trays */
    double feed_z;     /**< Feed composition */
    double feed_q;     /**< Feed thermal condition */
    double holdup;     /**< Tray holdup (kmol) */
} DistillationParams;

int distillation_observer_create(const DistillationParams *params,
                                  LuenbergerObserver **obs_out);
int distillation_observer_design(LuenbergerObserver *obs,
                                  double speed_factor);
DistillationParams distillation_default_params(void);

/* =========================================================================
 * L8: Time-Varying Observer for LTV Systems
 *
 * For linear time-varying systems: ẋ (t) = A(t)·x(t) + B(t)·u(t)
 * the observer gain L(t) can be scheduled as a function of time or
 * operating point.
 * ========================================================================= */

/**
 * @brief Time-varying observer with scheduled gain.
 *
 * Maintains a table of operating points with pre-computed gains L_i,
 * and interpolates between them based on a scheduling variable.
 */
typedef struct {
    double *schedule_points;    /**< Scheduling variable breakpoints (N values) */
    double *gains;              /**< Pre-computed gains (N × n × p), row-major */
    int     N;                  /**< Number of operating points */
    int     n, p;               /**< Observer dimensions */
    double  current_gain_norm;  /**< ||L|| at current operating point */
} ScheduledObserverGain;

/**
 * @brief Create a scheduled observer gain table.
 * @param N  number of operating points
 */
ScheduledObserverGain* scheduled_gain_create(int N, int n, int p);
void scheduled_gain_free(ScheduledObserverGain *sg);

/**
 * @brief Set the gain at a specific operating point.
 */
int scheduled_gain_set(ScheduledObserverGain *sg, int idx,
                        double schedule_value, const double *L);

/**
 * @brief Interpolate gain at the given scheduling variable.
 * Linear interpolation between the two nearest breakpoints.
 */
void scheduled_gain_interpolate(const ScheduledObserverGain *sg,
                                 double schedule_var, double *L_out);

/**
 * @brief Update observer gain based on scheduling variable.
 */
void luenberger_schedule_gain(LuenbergerObserver *obs,
                               const ScheduledObserverGain *sg,
                               double schedule_var);

/* =========================================================================
 * L7: Observer Performance Metrics
 * ========================================================================= */

/**
 * @brief Observer performance benchmark structure.
 */
typedef struct {
    double  rmse;            /**< Root-mean-square estimation error */
    double  max_error;       /**< Maximum absolute error */
    double  settling_time;   /**< Time to reach 2% error band */
    double  overshoot;       /**< Maximum error overshoot ratio */
    double  noise_gain;      /**< RMS(x̂) / RMS(y_noise) — noise amplification */
    double  bandwidth;       /**< Observer bandwidth (Hz, −3dB of error TF) */
    double  delay_est;       /**< Estimation delay (phase lag at bandwidth, ms) */
    int     is_converged;    /**< 1 if error < threshold at final time */
} ObserverMetrics;

/**
 * @brief Compute performance metrics by comparing observer estimate
 * against ground truth over a simulation.
 *
 * @param obs         configured observer
 * @param x_true      true state trajectory (n × n_steps), row-major (each row=time)
 * @param y_meas      measured outputs (p × n_steps)
 * @param u_applied   applied inputs (m × n_steps)
 * @param n_steps     number of time steps
 * @param dt          time step
 * @param metrics     output: computed performance metrics
 * @return 0 on success
 */
int observer_performance_metrics(const LuenbergerObserver *obs,
                                  const double *x_true,
                                  const double *y_meas,
                                  const double *u_applied,
                                  int n_steps, double dt,
                                  ObserverMetrics *metrics);

/**
 * @brief Print observer performance report.
 */
void observer_metrics_print(const ObserverMetrics *metrics);

/* =========================================================================
 * L7: Observer-In-The-Loop Simulation
 * ========================================================================= */

/**
 * @brief Simulate plant + observer in closed loop.
 *
 * This function runs a full simulation where the observer estimates
 * the plant state and provides it to a state feedback controller.
 * Demonstrates the Separation Principle in action.
 *
 * @param plant_A, plant_B, plant_C  plant model (continuous-time)
 * @param n, m, p                    dimensions
 * @param obs                        configured observer
 * @param K                          state feedback gain (m×n)
 * @param x0_true                    initial true state
 * @param x0_hat                     initial estimate
 * @param ref                        reference signal (m× n_steps), or NULL for zero
 * @param dt                         time step
 * @param n_steps                    number of steps
 * @param x_true_out                 output: true state trajectory (n × n_steps)
 * @param x_hat_out                  output: estimated state trajectory (n × n_steps)
 * @param u_out                      output: control input trajectory (m × n_steps)
 * @param y_out                      output: measured output trajectory (p × n_steps)
 * @return 0 on success
 */
int observer_in_loop_simulate(
    const double *plant_A, const double *plant_B, const double *plant_C,
    int n, int m, int p,
    LuenbergerObserver *obs,
    const double *K,
    const double *x0_true, const double *x0_hat,
    const double *ref,
    double dt, int n_steps,
    double *x_true_out, double *x_hat_out,
    double *u_out, double *y_out);

#ifdef __cplusplus
}
#endif

#endif /* OBSERVER_APPLICATIONS_H */
