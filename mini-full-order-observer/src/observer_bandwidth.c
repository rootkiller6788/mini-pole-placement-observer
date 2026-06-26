/**
 * @file observer_bandwidth.c
 * @brief Observer bandwidth design — pole placement, trade-off analysis
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L2: Observer bandwidth concept — speed vs noise trade-off
 *   L5: Bandwidth-based pole placement, geometric pole spreading,
 *       Butterworth pattern, Bessel pattern, ITAE optimal pattern
 *   L6: Bandwidth selection for canonical systems
 *   L8: Adaptive bandwidth scheduling
 *
 * Reference: Ogata (2010), Friedland (1986)
 *            Anderson & Moore, Optimal Filtering (1979)
 *            Graham & Lathrop, "Synthesis of optimum transient response" (1953)
 */

#include "observer_types.h"
#include "matrix_utils.h"
#include "observer_gain.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L5: Bandwidth-Based Observer Pole Placement Patterns
 * ========================================================================= */

/**
 * @brief Place observer poles with geometric spacing around bandwidth omega_bw.
 *
 * Poles are spread geometrically from omega_bw/r to omega_bw*r.
 * This provides a good balance between speed and noise sensitivity.
 *
 * For observer: typically 3-10x faster than controller bandwidth.
 *
 * @param omega_bw Desired observer bandwidth (rad/s)
 * @param spread_ratio Ratio of fastest to slowest pole (suggest: 3-5)
 * @param poles Output: array of n Complex pole locations
 */
int observer_bandwidth_geometric(const Matrix *A, const Matrix *C,
                                  double omega_bw, double spread_ratio,
                                  Matrix *L) {
    if (!A || !C || !L || omega_bw <= 0.0 || spread_ratio < 1.0) return -1;
    int n = A->rows;

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    if (n == 1) {
        poles[0].real = -omega_bw;
        poles[0].imag = 0.0;
    } else {
        double log_r = log(spread_ratio);
        for (int i = 0; i < n; i++) {
            double frac = (n > 1) ? (double)i / (double)(n - 1) : 0.5;
            poles[i].real = -omega_bw * exp(log_r * (frac - 0.5));
            poles[i].imag = 0.0;
        }
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/**
 * @brief Butterworth pole pattern — maximally flat magnitude response.
 *
 * Butterworth poles lie on a semicircle of radius omega_bw in the left half-plane:
 *   p_k = omega_bw * (-sin(theta_k) + j*cos(theta_k))
 *   theta_k = (2k + n - 1) * pi / (2n)
 *
 * Properties: Maximally flat at DC, monotonic roll-off.
 * This is a good default for observer design.
 *
 * Reference: Butterworth, "On the theory of filter amplifiers" (1930)
 */
int observer_bandwidth_butterworth(const Matrix *A, const Matrix *C,
                                    double omega_bw, Matrix *L) {
    if (!A || !C || !L || omega_bw <= 0.0) return -1;
    int n = A->rows;

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    for (int k = 0; k < n; k++) {
        double theta = (2.0 * (double)k + (double)n - 1.0) * M_PI / (2.0 * (double)n);
        poles[k].real = -omega_bw * sin(theta);
        poles[k].imag = omega_bw * cos(theta);
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/**
 * @brief Bessel pole pattern — maximally flat group delay (linear phase).
 *
 * Bessel poles provide the best transient response with minimal overshoot.
 * The poles are derived from Bessel polynomials.
 *
 * For observer: Bessel poles give minimal peaking in estimation error,
 * which is important when initial estimation error is large.
 *
 * Reference: Thomson, "Delay networks having maximally flat frequency
 *            characteristics" (1949)
 */
int observer_bandwidth_bessel(const Matrix *A, const Matrix *C,
                               double omega_bw, Matrix *L) {
    if (!A || !C || !L || omega_bw <= 0.0) return -1;
    int n = A->rows;

    /* Bessel polynomial coefficients (reverse order for pole computation) */
    /* Pre-computed for n = 1..4 */
    static const double bessel_poles[][4][2] = {
        {{1.0000, 0.0000}, {0.0000, 0.0000}, {0.0000, 0.0000}, {0.0000, 0.0000}}, /* n=1 */
        {{1.5000, 0.8660}, {1.5000, -0.8660}, {0.0000, 0.0000}, {0.0000, 0.0000}}, /* n=2 */
        {{2.3222, 0.0000}, {1.8389, 1.7544}, {1.8389, -1.7544}, {0.0000, 0.0000}}, /* n=3 */
        {{2.8962, 0.8672}, {2.8962, -0.8672}, {2.1038, 2.6574}, {2.1038, -2.6574}}, /* n=4 */
    };

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    if (n <= 4) {
        for (int i = 0; i < n; i++) {
            poles[i].real = -omega_bw * bessel_poles[n-1][i][0];
            poles[i].imag = omega_bw * bessel_poles[n-1][i][1];
        }
    } else {
        /* For n > 4: use Butterworth as approximation */
        for (int k = 0; k < n; k++) {
            double theta = (2.0 * (double)k + (double)n - 1.0) * M_PI / (2.0 * (double)n);
            poles[k].real = -omega_bw * sin(theta);
            poles[k].imag = omega_bw * cos(theta);
        }
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/**
 * @brief ITAE optimal pole pattern (Integral of Time-weighted Absolute Error).
 *
 * ITAE poles minimize the ITAE criterion for step responses.
 * These poles provide the best settling time with minimal overshoot.
 *
 * Reference: Graham & Lathrop, "The synthesis of optimum transient
 *            response: criteria and standard forms" (AIEE, 1953)
 */
int observer_bandwidth_itae(const Matrix *A, const Matrix *C,
                             double omega_bw, Matrix *L) {
    if (!A || !C || !L || omega_bw <= 0.0) return -1;
    int n = A->rows;

    /* ITAE optimal poles for step response (normalized to omega=1) */
    static const double itae_poles[][4][2] = {
        {{1.0000, 0.0000}, {0.0000, 0.0000}, {0.0000, 0.0000}, {0.0000, 0.0000}}, /* n=1 */
        {{1.0000, 1.0000}, {1.0000, -1.0000}, {0.0000, 0.0000}, {0.0000, 0.0000}}, /* n=2 */
        {{1.0000, 0.0000}, {0.7080, 1.0047}, {0.7080, -1.0047}, {0.0000, 0.0000}}, /* n=3 */
        {{0.9945, 0.9945}, {0.9945, -0.9945}, {0.3789, 1.6681}, {0.3789, -1.6681}}, /* n=4 */
    };

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    /* Scale: multiply real and imag parts by bandwidth */
    if (n <= 4) {
        for (int i = 0; i < n; i++) {
            poles[i].real = -omega_bw * itae_poles[n-1][i][0];
            poles[i].imag = omega_bw * itae_poles[n-1][i][1];
        }
    } else {
        /* For n > 4: use geometric spread */
        observer_bandwidth_geometric(A, C, omega_bw, 3.0, L);
        free(poles);
        return 0;
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/* =========================================================================
 * L5: Observer Timescale Specification
 * ========================================================================= */

/**
 * @brief Design observer based on desired time constant.
 *
 * Places all observer poles at -1/tau (real, repeated).
 * This gives error decay as exp(-t/tau).
 *
 * For control applications: tau_observer = tau_controller / 3 to tau_controller / 10
 * (observer should be 3-10x faster than controller).
 *
 * @param tau Desired time constant (seconds)
 */
int observer_bandwidth_timescale(const Matrix *A, const Matrix *C,
                                  double tau, Matrix *L) {
    if (!A || !C || !L || tau <= 0.0) return -1;
    int n = A->rows;

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    double omega_bw = 1.0 / tau;
    for (int i = 0; i < n; i++) {
        /* Slightly spread to avoid repeated poles (numerical issues) */
        poles[i].real = -omega_bw * (1.0 + 0.1 * (double)i);
        poles[i].imag = 0.0;
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/**
 * @brief Design observer with specified settling time (2% criterion).
 *
 * Places observer poles to achieve t_s settling time.
 * Assumes dominant pole pair: omega_n = 4.6 / (zeta * t_s).
 */
int observer_bandwidth_settling_time(const Matrix *A, const Matrix *C,
                                      double t_s, double damping,
                                      Matrix *L) {
    if (!A || !C || !L || t_s <= 0.0 || damping <= 0.0) return -1;
    int n = A->rows;

    double omega_n = 4.6 / (damping * t_s);
    (void)omega_n; /* omega_n used directly for pole computation */

    Complex *poles = (Complex *)malloc((size_t)n * sizeof(Complex));
    if (!poles) return -1;

    if (damping < 1.0) {
        /* Underdamped dominant pair */
        double omega_d = omega_n * sqrt(1.0 - damping * damping);
        for (int i = 0; i < n; i += 2) {
            poles[i].real = -damping * omega_n;
            poles[i].imag = omega_d;
            if (i + 1 < n) {
                poles[i+1].real = -damping * omega_n;
                poles[i+1].imag = -omega_d;
            }
        }
        /* Extra real poles (if n is odd): place further left */
        if (n % 2 == 1) {
            poles[n-1].real = -2.0 * damping * omega_n;
            poles[n-1].imag = 0.0;
        }
    } else {
        /* Overdamped: spread two dominant real poles */
        double p1 = -damping * omega_n + omega_n * sqrt(damping * damping - 1.0);
        double p2 = -damping * omega_n - omega_n * sqrt(damping * damping - 1.0);
        poles[0].real = p1; poles[0].imag = 0.0;
        poles[1].real = p2; poles[1].imag = 0.0;
        for (int i = 2; i < n; i++) {
            poles[i].real = 2.0 * p2; /* Remaining poles further left */
            poles[i].imag = 0.0;
        }
    }

    int result = observer_gain_dual_ackermann(A, C, poles, L);
    free(poles);
    return result;
}

/* =========================================================================
 * L6: Bandwidth Recommendation for Canonical Systems
 * ========================================================================= */

/**
 * @brief Recommend observer bandwidth based on system characteristics.
 *
 * Heuristics based on control engineering practice:
 * - Observer bandwidth = 3-10x controller bandwidth
 * - Or: observer bandwidth = 5x dominant plant pole
 * - Or: observer bandwidth limited by sensor noise corner frequency
 *
 * @param dominant_pole Dominant plant pole location (most positive real part)
 * @param controller_bw Controller closed-loop bandwidth (rad/s)
 * @param noise_corner Sensor noise corner frequency (rad/s, or 0 if unknown)
 * @return Recommended observer bandwidth (rad/s).
 */
double observer_bandwidth_recommend(double dominant_pole,
                                     double controller_bw,
                                     double noise_corner) {
    double bw_from_plant = 5.0 * fabs(dominant_pole);
    double bw_from_controller = 5.0 * controller_bw;

    double bw = (bw_from_plant > bw_from_controller) ? bw_from_plant : bw_from_controller;

    /* Upper bound from noise considerations */
    if (noise_corner > 0.0 && bw > noise_corner) {
        bw = noise_corner * 0.5; /* Stay below noise corner */
    }

    /* Lower bound: at least 2x dominant plant dynamics */
    if (bw < 2.0 * fabs(dominant_pole)) {
        bw = 2.0 * fabs(dominant_pole);
    }

    return bw;
}

/**
 * @brief Analyze bandwidth-speed-noise trade-off.
 *
 * For a given plant and noise level, computes the trade-off curve:
 * - Faster bandwidth -> faster convergence but more noise amplification
 * - Slower bandwidth -> less noise but slower convergence
 *
 * @param noise_intensity Measurement noise standard deviation
 * @param n_points Number of bandwidth points to evaluate
 * @param bw_range [bw_min, bw_max]
 * @param convergence_rates Output: convergence rate at each bandwidth
 * @param noise_gains Output: noise gain at each bandwidth
 * @return 0 on success, -1 on error.
 */
int observer_bandwidth_tradeoff(const Matrix *A, const Matrix *C,
                                 double noise_intensity,
                                 int n_points, const double *bw_range,
                                 Vector *convergence_rates,
                                 Vector *noise_gains) {
    if (!A || !C || !bw_range || !convergence_rates || !noise_gains) return -1;
    int n = A->rows;

    double bw_min = bw_range[0], bw_max = bw_range[1];
    for (int i = 0; i < n_points; i++) {
        double frac = (n_points > 1) ? (double)i / (double)(n_points - 1) : 0.5;
        double bw = bw_min + (bw_max - bw_min) * frac;

        /* Design observer at this bandwidth */
        Matrix *L = matrix_create(n, C->rows);
        if (observer_bandwidth_butterworth(A, C, bw, L) == 0) {
            Matrix *A_obs = matrix_create(n, n);
            Matrix *LC = matrix_create(n, n);
            matrix_multiply(L, C, LC);
            matrix_subtract(A, LC, A_obs);

            convergence_rates->data[i] = -eigen_spectral_abscissa(A_obs);

            /* Noise gain = DC gain norm */
            Matrix *Ainv = matrix_create(n, n);
            Matrix *Acopy = matrix_create_copy(A_obs);
            if (matrix_inverse(Acopy, Ainv) == 0) {
                Matrix *DC = matrix_create(n, C->rows);
                matrix_multiply(Ainv, L, DC);
                matrix_scale(DC, -1.0, DC);
                noise_gains->data[i] = matrix_norm_frobenius(DC) * noise_intensity;
                matrix_free(DC);
            }
            matrix_free(Acopy); matrix_free(Ainv);
            matrix_free(A_obs); matrix_free(LC);
        }
        matrix_free(L);
    }
    return 0;
}

/* =========================================================================
 * L8: Adaptive Bandwidth Scheduling
 * ========================================================================= */

/**
 * @brief Compute adaptive observer bandwidth based on estimation error.
 *
 * Strategy: Use high bandwidth when error is large (fast convergence needed),
 * then reduce bandwidth as error decreases (reduce noise amplification).
 *
 * bw(t) = bw_max - (bw_max - bw_min) * exp(-||e(t)|| / e_threshold)
 *
 * @param error_norm Current estimation error norm
 * @param bw_min Minimum bandwidth (steady-state, noise-optimal)
 * @param bw_max Maximum bandwidth (transient, fast convergence)
 * @param e_threshold Error level where transition occurs
 * @return Adaptive bandwidth.
 */
double observer_adaptive_bandwidth(double error_norm,
                                    double bw_min, double bw_max,
                                    double e_threshold) {
    if (e_threshold <= 0.0) return bw_max;
    double ratio = error_norm / e_threshold;
    double blend = exp(-ratio);
    return bw_min + (bw_max - bw_min) * blend;
}
