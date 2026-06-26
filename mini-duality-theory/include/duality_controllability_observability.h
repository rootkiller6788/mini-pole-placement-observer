#ifndef DUALITY_CONTROLLABILITY_OBSERVABILITY_H
#define DUALITY_CONTROLLABILITY_OBSERVABILITY_H

/**
 * @file duality_controllability_observability.h
 * @brief Controllability ↔ Observability Duality
 *
 * The fundamental duality theorem of Kalman (1960):
 *   Σ = (A, B, C) is completely controllable
 *       ⇔
 *   Σ_d = (A^T, C^T, B^T) is completely observable
 *
 * This equivalence allows us to test controllability of Σ by testing
 * observability of Σ_d, and vice versa. It is the cornerstone of the
 * duality principle in linear systems theory.
 *
 * Knowledge points:
 *   L1: Controllability/Observability matrix definitions
 *   L2: PBH (Popov-Belevitch-Hautus) test duality
 *   L4: Kalman Duality Theorem (controllability ⇔ observability)
 *   L5: Numerical rank computation for C/O matrices
 *   L8: Output controllability and input observability duality
 *
 * References:
 *   Kalman (1960), "On the General Theory of Control Systems"
 *   Hautus (1969), "Controllability and observability conditions"
 *   Kailath (1980), "Linear Systems", Chapter 2
 */

#include "duality_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   L1: Controllability Matrix
   ==================================================================== */

/**
 * @brief Controllability matrix: C = [B, AB, A²B, ..., A^{n-1}B]
 *
 * The system (A,B) is controllable iff rank(C) = n (Kalman rank condition).
 */
typedef struct {
    double *C;           /**< Controllability matrix, n x (n*m)     */
    int     n;           /**< State dimension                       */
    int     m;           /**< Input dimension                       */
    int     rank;        /**< Numerical rank of C                   */
    double  det;         /**< Determinant if n=m (square C) else NaN*/
    double  condition;   /**< Condition number (ratio σ_max/σ_min)  */
    bool    is_controllable;
    bool    is_stabilizable;
    double  *uncontrollable_modes; /**< Uncontrollable eigenvalues  */
    int     num_uncontrollable;
} controllability_matrix_t;

/* ====================================================================
   L1: Observability Matrix
   ==================================================================== */

/**
 * @brief Observability matrix: O = [C^T, A^T C^T, ..., (A^T)^{n-1} C^T]^T
 *
 * The system (A,C) is observable iff rank(O) = n.
 * Note: O^T = [C; CA; CA²; ...; CA^{n-1}] (stacked rows)
 */
typedef struct {
    double *O;           /**< Observability matrix, (n*p) x n */
    double *O_trans;     /**< O^T for convenience, n x (n*p)  */
    int     n;           /**< State dimension                 */
    int     p;           /**< Output dimension                */
    int     rank;        /**< Numerical rank                  */
    double  condition;   /**< Condition number                */
    bool    is_observable;
    bool    is_detectable;
    double  *unobservable_modes; /**< Unobservable eigenvalues*/
    int     num_unobservable;
} observability_matrix_t;

/* ====================================================================
   L2: PBH Test (Hautus Lemma) Duality
   ==================================================================== */

/**
 * @brief PBH test parameters for controllability and observability.
 *
 * Controllability PBH: rank([λI - A,  B]) = n,  ∀λ ∈ σ(A)
 * Observability  PBH: rank([λI - A;  C]) = n,  ∀λ ∈ σ(A)
 *
 * Duality: The PBH test for controllability of (A,B) is equivalent to
 *          the PBH test for observability of (A^T, B^T).
 */
typedef struct {
    double  *lambda;         /**< Eigenvalues to test                */
    int     num_lambda;      /**< Number of eigenvalues              */
    double  *pbh_ctrb;       /**< PBH controllability rank per λ     */
    double  *pbh_obsrv;      /**< PBH observability rank per λ       */
    int     *ctrb_defect;    /**< Rank defect for controllability    */
    int     *obsrv_defect;   /**< Rank defect for observability      */
    int     n, m, p;
    bool    ctrb_passed;     /**< All PBH controllability tests pass */
    bool    obsrv_passed;    /**< All PBH observability tests pass   */
    bool    duality_holds;   /**< ctrb_passed ⇔ obsrv_passed (dual)  */
} pbh_test_t;

/* ====================================================================
   L4: Kalman Duality Theorem Verification
   ==================================================================== */

/**
 * @brief Kalman duality verification result.
 *
 * The theorem: Σ = (A,B,C) controllable ⇔ Σ_d = (A^T, C^T, B^T) observable.
 * This struct captures both sides and the verification.
 */
typedef struct {
    controllability_matrix_t  ctrl_primal;   /**< Controllability of Σ   */
    observability_matrix_t    obsrv_dual;    /**< Observability of Σ_d   */
    int    n;
    bool   theorem_verified;  /**< ctrl_primal.is_controllable == obsrv_dual.is_observable */
    bool   rank_match;        /**< rank(ctrl_primal) == rank(obsrv_dual)  */
    double svd_diff;          /**< ||σ(C) - σ(O_d)||_2 (singular value diff) */
} kalman_duality_result_t;

/* ====================================================================
   L4: Controllability Gramian Duality
   ==================================================================== */

/**
 * @brief Controllability Gramian W_c = ∫₀^∞ e^{At} B B^T e^{A^T t} dt
 *
 * Solves Lyapunov equation: A W_c + W_c A^T + B B^T = 0
 * (A stable is required for finite Gramian)
 */
typedef struct {
    double *W_c;          /**< Controllability Gramian, n x n         */
    double *W_o;          /**< Observability Gramian, n x n           */
    int     n;
    double  trace_Wc;     /**< trace(W_c) = total input energy        */
    double  trace_Wo;     /**< trace(W_o) = total output energy       */
    double  det_Wc;       /**< det(W_c) = 0 if not fully controllable */
    double  det_Wo;       /**< det(W_o) = 0 if not fully observable   */
    bool    is_controllable;
    bool    is_observable;
} gramian_pair_t;

/* ====================================================================
   L8: Output Controllability Duality
   ==================================================================== */

/**
 * @brief Output controllability: Can we steer y to any desired value?
 *
 * Output controllability matrix: C_c_out = [C*B, C*A*B, ..., C*A^{n-1}*B, D]
 * Duality: output controllability of Σ ↔ input observability of Σ_d
 */
typedef struct {
    double *output_ctrb;     /**< Output controllability matrix   */
    int     rank;
    bool    is_output_controllable;
    int     n, m, p;
} output_controllability_t;

/* ====================================================================
   Memory Management
   ==================================================================== */

controllability_matrix_t  controllability_matrix_alloc(int n, int m);
void                      controllability_matrix_free(controllability_matrix_t *cm);
int                       controllability_matrix_compute(const ss_system_t *sys,
                                                         controllability_matrix_t *cm);

observability_matrix_t    observability_matrix_alloc(int n, int p);
void                      observability_matrix_free(observability_matrix_t *om);
int                       observability_matrix_compute(const ss_system_t *sys,
                                                       observability_matrix_t *om);

pbh_test_t                pbh_test_alloc(int n, int m, int p, int num_lambda);
void                      pbh_test_free(pbh_test_t *pbh);
int                       pbh_test_compute(const ss_system_t *sys, pbh_test_t *pbh);

kalman_duality_result_t   kalman_duality_result_alloc(int n, int m, int p);
void                      kalman_duality_result_free(kalman_duality_result_t *kd);

gramian_pair_t            gramian_pair_alloc(int n);
void                      gramian_pair_free(gramian_pair_t *gp);
int                       gramian_pair_compute(const ss_system_t *sys,
                                               gramian_pair_t *gp);

output_controllability_t  output_controllability_alloc(int n, int m, int p);
void                      output_controllability_free(output_controllability_t *oc);

#ifdef __cplusplus
}
#endif
#endif /* DUALITY_CONTROLLABILITY_OBSERVABILITY_H */
