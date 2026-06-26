/**
 * @file compensator_equivalent.h
 * @brief Equivalent Feedback Compensator — Transfer function representation
 *        of the observer-based controller
 * @module mini-observer-based-control
 *
 * An observer-based state feedback controller can be represented as a
 * classical feedback compensator K(s) in the forward path. This provides
 * a bridge between modern state-space methods and classical frequency-domain
 * analysis (Bode, Nyquist, root locus of the equivalent compensator).
 *
 * Knowledge coverage:
 *   L1: Compensator transfer function definition, state-space to TF conversion
 *   L2: Equivalence between observer-based control and dynamic compensation
 *   L3: Transfer function matrices from state-space realizations
 *   L4: Internal stability of the equivalent compensator
 *   L5: Computation of compensator poles and zeros
 *   L6: Frequency-domain analysis of observer-based controllers
 *
 * Equivalent compensator (from y to u, negative feedback convention):
 *   K_comp(s) = K (sI - (A - BK - LC))^{-1} L
 *
 * The compensator is of the same order n as the plant.
 * Its poles are the roots of det(sI - (A - BK - LC)) = 0.
 *
 * References:
 *   Doyle & Stein, "Robustness with Observers" (IEEE TAC, 1979)
 *   Maciejowski, "Multivariable Feedback Design" (1989) Ch. 5
 *   Skogestad & Postlethwaite, "Multivariable Feedback Control" (2005) Ch. 4
 *   MIT 6.302 / Stanford ENGR207B / Purdue ME 675
 */

#ifndef COMPENSATOR_EQUIVALENT_H
#define COMPENSATOR_EQUIVALENT_H

#include "observer_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Compensator Data Types
 * ========================================================================= */

/**
 * @brief Transfer function representation of a SISO compensator.
 *
 * K(s) = (b0 + b1*s + ... + bm*s^m) / (a0 + a1*s + ... + an*s^n)
 */
typedef struct {
    double *num;        /**< Numerator coefficients (ascending powers) */
    double *den;        /**< Denominator coefficients (ascending powers) */
    int     num_order;  /**< Highest power in numerator */
    int     den_order;  /**< Highest power in denominator */
    double  dc_gain;    /**< K(0) */
    double *poles_re;   /**< Compensator pole real parts */
    double *poles_im;   /**< Compensator pole imaginary parts */
    int     n_poles;    /**< Number of poles (= n) */
    double *zeros_re;   /**< Compensator zero real parts */
    double *zeros_im;   /**< Compensator zero imaginary parts */
    int     n_zeros;    /**< Number of zeros (≤ n) */
} CompensatorTF;

/**
 * @brief MIMO compensator as a transfer function matrix.
 *
 * For a p-output, m-input system, the compensator K(s) is an m×p matrix
 * of transfer functions.
 */
typedef struct {
    int     m;          /**< Number of compensator inputs (= plant outputs p) */
    int     p;          /**< Number of compensator outputs (= plant inputs m) */
    int     n;          /**< Compensator state order (= plant order n) */
    double *A_c;        /**< Compensator A matrix (n×n) */
    double *B_c;        /**< Compensator B matrix (n×p) */
    double *C_c;        /**< Compensator C matrix (m×n) */
    double *D_c;        /**< Compensator D matrix (m×p) */
} CompensatorSS;

/**
 * @brief Frequency response point of the equivalent compensator.
 */
typedef struct {
    double omega;       /**< Frequency (rad/s) */
    double mag;         /**< Magnitude (absolute value for SISO, max SV for MIMO) */
    double phase;       /**< Phase (degrees) */
    double real_part;   /**< Real part */
    double imag_part;   /**< Imaginary part */
} CompensatorFreqPoint;

/* =========================================================================
 * L1/L5: Compensator Transfer Function Computation
 * ========================================================================= */

/**
 * @brief Compute the equivalent feedback compensator in state-space form.
 *
 * From observer-based controller:
 *   A_c = A - B K - L C
 *   B_c = L
 *   C_c = K
 *   D_c = 0
 *
 * This is the state-space realization of the compensator transfer function
 * K_comp(s) = K (sI - A_c)^{-1} L.
 *
 * @param obc  Fully designed controller (K and L must be set)
 * @param cs   Output compensator state-space (allocated by caller)
 * @return     0 on success
 */
int ce_compute_compensator_ss(const ObserverBasedController *obc,
                               CompensatorSS *cs);

/**
 * @brief Compute the equivalent compensator as a SISO transfer function.
 *
 * Valid only for SISO systems (m=1, p=1). For MIMO, use ce_compute_compensator_ss.
 *
 * @param obc  Controller (SISO only, m=1, p=1)
 * @param tf   Output transfer function (allocated by caller, will be filled)
 * @return     0 on success, -1 if not SISO
 */
int ce_compute_compensator_tf(const ObserverBasedController *obc,
                               CompensatorTF *tf);

/**
 * @brief Allocate a CompensatorTF for given orders.
 */
CompensatorTF* ce_tf_create(int num_order, int den_order);

/**
 * @brief Free a CompensatorTF.
 */
void ce_tf_free(CompensatorTF *tf);

/**
 * @brief Allocate a CompensatorSS.
 */
CompensatorSS* ce_ss_create(int n, int m, int p);

/**
 * @brief Free a CompensatorSS.
 */
void ce_ss_free(CompensatorSS *cs);

/* =========================================================================
 * L5: Frequency-Domain Analysis
 * ========================================================================= */

/**
 * @brief Evaluate the compensator transfer function at frequency ω.
 *
 * For SISO: computes K(jω) = K (jω I - A_c)^{-1} L
 * For MIMO: computes the transfer function matrix at jω.
 *
 * @param cs    Compensator in state-space form
 * @param omega Frequency (rad/s)
 * @param fp    Output frequency point
 * @return      0 on success
 */
int ce_frequency_response(const CompensatorSS *cs, double omega,
                           CompensatorFreqPoint *fp);

/**
 * @brief Compute the Bode magnitude and phase of the SISO compensator
 *        over a frequency range.
 *
 * @param cs      Compensator (SISO only)
 * @param omega   Array of frequencies
 * @param n_freq  Number of frequencies
 * @param mag     Output magnitude (dB)
 * @param phase   Output phase (degrees)
 * @return        0 on success
 */
int ce_bode_response(const CompensatorSS *cs,
                      const double *omega, int n_freq,
                      double *mag, double *phase);

/* =========================================================================
 * L2/L3: Compensator Properties
 * ========================================================================= */

/**
 * @brief Compute the DC gain of the compensator: K_comp(0).
 *
 * For stable A_c: K_comp(0) = -C_c * inv(A_c) * B_c + D_c
 */
int ce_dc_gain(const CompensatorSS *cs, double *gain);

/**
 * @brief Compute the roll-off rate of the compensator at high frequencies.
 *
 * Determines the relative degree: relative_degree = n_poles - n_zeros.
 * The roll-off is -20 * relative_degree dB/decade.
 */
int ce_relative_degree(const CompensatorTF *tf);

/**
 * @brief Check if the compensator is minimum phase (all zeros in LHP).
 */
int ce_is_minimum_phase(const CompensatorTF *tf);

/**
 * @brief Check if the compensator is stable (all poles in LHP).
 */
int ce_is_stable(const CompensatorSS *cs);

/* =========================================================================
 * L5: Poles and Zeros of the Equivalent Compensator
 * ========================================================================= */

/**
 * @brief Compute the poles of the equivalent compensator.
 *
 * The compensator poles are the eigenvalues of A_c = A - BK - LC.
 * These are distinct from both the closed-loop eigenvalues (A-BK)
 * and the observer eigenvalues (A-LC).
 *
 * @param cs       Compensator
 * @param eig_re   Output real parts (n values)
 * @param eig_im   Output imaginary parts (n values)
 * @return         0 on success
 */
int ce_compensator_poles(const CompensatorSS *cs, double *eig_re, double *eig_im);

/**
 * @brief Compute the transmission zeros of the equivalent compensator.
 *
 * Zeros are the values of s where the transfer function matrix
 * loses rank. For SISO, zeros are roots of the numerator polynomial.
 *
 * For observer-based compensator, zeros relate to the observer
 * dynamics and can provide insights into performance limitations.
 *
 * @param cs       Compensator (SISO)
 * @param zeros_re Output zero real parts
 * @param zeros_im Output zero imaginary parts
 * @param n_zeros  Output number of zeros
 * @return         0 on success
 */
int ce_compensator_zeros(const CompensatorSS *cs,
                          double *zeros_re, double *zeros_im, int *n_zeros);

/* =========================================================================
 * L4: Internal Stability Analysis
 * ========================================================================= */

/**
 * @brief Verify that the compensator is internally stable.
 *
 * A compensator is internally stable if all eigenvalues of A_c
 * have negative real parts. This is required for the compensator
 * to be realizable as a stable dynamic system.
 *
 * Theorem (L4): If the observer is stable (A-LC Hurwitz) and the
 * feedback is stabilizing (A-BK Hurwitz), then the compensator
 * A_c = A - BK - LC may or may not be stable. Internal stability
 * of the compensator is NOT guaranteed by the separation principle.
 *
 * @param cs   Compensator
 * @param tol  Tolerance for eigenvalue real part check
 * @return     1 if internally stable
 */
int ce_is_internally_stable(const CompensatorSS *cs, double tol);

/* =========================================================================
 * L8: Loop Transfer Recovery (LTR)
 * ========================================================================= */

/**
 * @brief Compute the loop transfer function at the plant input.
 *
 * L_i(s) = K (sI - A)^{-1} B  (state feedback loop)
 * L_o(s) = K (sI - A + BK + LC)^{-1} L C (sI - A)^{-1} B (observer-based)
 *
 * LTR aims to make the observer-based loop recover the state-feedback
 * loop properties by tuning the observer gain L (or feedback gain K).
 *
 * @param obc    Controller
 * @param s_real Real part of Laplace variable
 * @param s_imag Imaginary part of Laplace variable
 * @param Li_re  Output: state feedback loop real part
 * @param Li_im  Output: state feedback loop imaginary part
 * @param Lo_re  Output: observer-based loop real part
 * @param Lo_im  Output: observer-based loop imaginary part
 * @return       0 on success
 */
int ce_loop_transfer(const ObserverBasedController *obc,
                      double s_real, double s_imag,
                      double *Li_re, double *Li_im,
                      double *Lo_re, double *Lo_im);

/**
 * @brief Compute the LTR recovery error at a given frequency.
 *
 * recovery_error = ||L_o(jω) - L_i(jω)|| / ||L_i(jω)||
 *
 * Low recovery error indicates good LTR performance.
 */
double ce_ltr_recovery_error(const ObserverBasedController *obc, double omega);

/* =========================================================================
 * L2/L5: Utility
 * ========================================================================= */

/**
 * @brief Print the compensator transfer function in rational form.
 */
void ce_print_tf(const CompensatorTF *tf);

/**
 * @brief Print compensator state-space matrices.
 */
void ce_print_ss(const CompensatorSS *cs);

/**
 * @brief Evaluate the SISO compensator at a complex frequency s.
 *
 * K(s) = num(s) / den(s) at complex s.
 */
int ce_eval_tf(const CompensatorTF *tf, double s_real, double s_imag,
                double *out_real, double *out_imag);

/**
 * @brief Compute the step response of the compensator (from y to u).
 *
 * Simulates the compensator dynamics:
 *   dx_c/dt = A_c x_c + B_c y
 *   u = C_c x_c + D_c y
 *
 * with y being a unit step input.
 */
int ce_step_response(const CompensatorSS *cs, double t_end, double dt,
                      double *t_out, double *u_out, int max_steps,
                      int *n_steps);

#ifdef __cplusplus
}
#endif

#endif /* COMPENSATOR_EQUIVALENT_H */