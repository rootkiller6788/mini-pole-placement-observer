/**
 * @file compensator.h
 * @brief Dynamic compensator transfer function and frequency-domain analysis
 * @module mini-separation-principle
 *
 * Knowledge coverage:
 *   L1: Compensator transfer function C(s), return ratio, sensitivity
 *   L2: Two-degree-of-freedom control, internal model principle
 *   L3: Rational transfer functions, polynomial matrices, state-space to TF
 *   L4: Internal stability, Youla parameterization
 *   L5: Frequency response computation, loop transfer recovery
 *   L6: Observer-based compensator as canonical dynamic controller
 *
 * Reference: Zhou, Doyle & Glover, Robust and Optimal Control (1996)
 *            Doyle & Stein, "Robustness with observers" (IEEE TAC, 1979)
 *            Skogestad & Postlethwaite, Multivariable Feedback Control (2005)
 */

#ifndef MINI_SEP_PRINCIPLE_COMPENSATOR_H
#define MINI_SEP_PRINCIPLE_COMPENSATOR_H

#include "matrix.h"
#include "eigen.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L3: Transfer Function Definition
 * ========================================================================= */

/**
 * @brief Single-input single-output transfer function:
 * G(s) = (b_0 s^m + ... + b_m) / (s^n + a_1 s^{n-1} + ... + a_n)
 *
 * Represented as numerator/denominator coefficient arrays.
 */
typedef struct {
    int     num_deg;     /* numerator degree m */
    int     den_deg;     /* denominator degree n (system order) */
    double *num;         /* [b_0, ..., b_m] of length m+1 */
    double *den;         /* [1, a_1, ..., a_n] of length n+1; den[0] = 1 */
} TransferFunction;

/** @brief Create transfer function from coefficient arrays */
TransferFunction *tf_create(int den_deg, const double *den, int num_deg, const double *num);

/** @brief Create transfer function from state-space (A,b,c,d) SISO */
TransferFunction *tf_from_state_space(const Matrix *A, const Matrix *b,
                                        const Matrix *c, double d);

/** @brief Free transfer function */
void tf_free(TransferFunction *tf);

/** @brief Evaluate transfer function at s = sigma + j*omega */
Complex tf_evaluate(const TransferFunction *tf, Complex s);

/** @brief Compute poles of transfer function (roots of denominator) */
EigenResult *tf_poles(const TransferFunction *tf);

/** @brief Compute zeros of transfer function (roots of numerator) */
EigenResult *tf_zeros(const TransferFunction *tf);

/** @brief Compute DC gain: G(0) = b_m / a_n */
double tf_dc_gain(const TransferFunction *tf);

/* =========================================================================
 * L5: Frequency Response
 * ========================================================================= */

/**
 * @brief Bode plot data: magnitude (dB) and phase (deg) at given frequencies.
 */
typedef struct {
    int      n_freq;
    double  *omega;     /* frequency vector (rad/s) */
    double  *mag_db;    /* magnitude in dB: 20*log10(|G(jw)|) */
    double  *phase_deg; /* phase in degrees */
} BodeData;

/** @brief Allocate Bode data for n frequency points */
BodeData *bode_data_create(int n_freq);

/** @brief Free Bode data */
void bode_data_free(BodeData *bd);

/**
 * @brief Compute frequency response of transfer function.
 * @param tf      Transfer function
 * @param omega   Frequency vector (rad/s)
 * @param n_freq  Number of frequency points
 * @return        Bode data with magnitude and phase
 */
BodeData *bode_compute(const TransferFunction *tf,
                        const double *omega, int n_freq);

/**
 * @brief Compute frequency response of state-space system.
 * G(jw) = C (jw I - A)^{-1} B + D
 */
BodeData *bode_compute_state_space(const Matrix *A, const Matrix *B,
                                    const Matrix *C, const Matrix *D,
                                    const double *omega, int n_freq);

/**
 * @brief Find gain crossover frequency: |G(jw_gc)| = 1 (0 dB).
 */
double bode_gain_crossover(const BodeData *bd);

/**
 * @brief Find phase crossover frequency: angle(G(jw_pc)) = -180 deg.
 */
double bode_phase_crossover(const BodeData *bd);

/**
 * @brief Compute gain margin from Bode data.
 * GM = -20*log10(|G(jw_pc)|) at w_pc where phase = -180 deg.
 */
double bode_gain_margin(const BodeData *bd);

/**
 * @brief Compute phase margin from Bode data.
 * PM = 180 + angle(G(jw_gc)) at w_gc where |G| = 0 dB.
 */
double bode_phase_margin(const BodeData *bd);

/* =========================================================================
 * L1/L4: Loop Transfer Functions
 * ========================================================================= */

/**
 * @brief Compute loop transfer function: L(s) = P(s) * C(s).
 *
 * For observer-based compensator:
 *   C(s) = K (sI - A + B K + L C)^{-1} L
 *
 * @param A      n x n plant system matrix
 * @param B      n x 1 plant input vector (SISO)
 * @param C      1 x n plant output vector (SISO)
 * @param K      1 x n state feedback gain
 * @param L      n x 1 observer gain
 * @return       Loop transfer function L(s) = C(s) * P(s)
 */
TransferFunction *compensator_loop_tf(const Matrix *A, const Matrix *B,
                                        const Matrix *C, const Matrix *K,
                                        const Matrix *L);

/**
 * @brief Compute sensitivity function: S(s) = 1 / (1 + L(s)).
 */
TransferFunction *sensitivity_tf(const TransferFunction *L);

/**
 * @brief Compute complementary sensitivity: T(s) = L(s) / (1 + L(s)).
 */
TransferFunction *complementary_sensitivity_tf(const TransferFunction *L);

/* =========================================================================
 * L6/L7: Compensator Implementation
 * ========================================================================= */

/**
 * @brief Discretize a continuous-time transfer function using Tustin method.
 * s = (2/T) * (z-1)/(z+1). Preserves stability.
 */
TransferFunction *tf_discretize_tustin(const TransferFunction *tf, double Ts);

/**
 * @brief Discretize using zero-order hold (ZOH) method.
 * Standard for digital control with sample-and-hold.
 */
TransferFunction *tf_discretize_zoh(const TransferFunction *tf, double Ts);

/**
 * @brief Convert transfer function to controllable canonical state-space.
 * Single-output system: y(s)/u(s) = b(s)/a(s).
 *
 * A = [ -a_1  -a_2  ...  -a_n ]
 *     [  1      0   ...   0   ]
 *     [  0      1   ...   0   ]
 *     [  ...   ...  ...  ...  ]
 *     [  0      0   ...   0   ]
 * b = [1, 0, ..., 0]^T
 * c = [b_0, b_1, ..., b_m, 0, ..., 0]
 */
int tf_to_controllable_canonical(const TransferFunction *tf,
                                  Matrix *A, Matrix *b, Matrix *c);

/**
 * @brief Convert state-space to transfer function via Leverrier algorithm.
 * G(s) = C adj(sI - A) B / det(sI - A).
 */
int state_space_to_tf(const Matrix *A, const Matrix *B, const Matrix *C,
                       int output_idx, int input_idx,
                       TransferFunction **tf);

/* =========================================================================
 * L8: Loop Transfer Recovery (LTR)
 * ========================================================================= */

/**
 * @brief Loop transfer recovery at plant input.
 *
 * Doyle-Stein procedure (L8): Design Kalman filter with Q = Q0 + rho*B*B^T,
 * let rho -> infinity to recover full-state feedback loop transfer properties.
 */
int ltr_at_input(const Matrix *A, const Matrix *B, const Matrix *C,
                  const Matrix *K_lqr, double rho,
                  Matrix *L_recovered);

/**
 * @brief Loop transfer recovery at plant output.
 * Dual of LTR at input: recovers Kalman filter loop properties.
 */
int ltr_at_output(const Matrix *A, const Matrix *B, const Matrix *C,
                   const Matrix *L_kf, double rho,
                   Matrix *K_recovered);

/* =========================================================================
 * Utility
 * ========================================================================= */

/** @brief Print transfer function in rational form */
void tf_print(const TransferFunction *tf, const char *label);

/** @brief Multiply two transfer functions: H(s) = G1(s) * G2(s) */
TransferFunction *tf_multiply(const TransferFunction *G1, const TransferFunction *G2);

/** @brief Add two transfer functions: H(s) = G1(s) + G2(s) */
TransferFunction *tf_add(const TransferFunction *G1, const TransferFunction *G2);

/** @brief Feedback interconnection: H = G / (1 + G*H_fb) */
TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H_fb);

#ifdef __cplusplus
}
#endif

#endif /* MINI_SEP_PRINCIPLE_COMPENSATOR_H */
