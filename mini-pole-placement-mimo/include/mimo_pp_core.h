/**
 * @file mimo_pp_core.h
 * @brief MIMO Pole Placement — Core Algorithms
 *
 * L1-L5: Wonham's theorem, Hautus/PBH tests, Ackermann,
 *        Bass-Gura, direct canonical form.
 *
 * Course: MIT 6.245, Stanford ENGR207B, Berkeley ME232,
 *         Caltech CDS 240, Cambridge 4F2, ETH 151-0555
 */

#ifndef MIMO_PP_CORE_H
#define MIMO_PP_CORE_H

#include "mimo_pp_types.h"

/* === L4: Controllability tests ================================= */
int  mimo_controllability_matrix(const MimoSystem *sys, ControllabilityMatrix *cmat);
int  matrix_rank_svd(const Matrix *A, double tol);
bool mimo_hautus_test(const MimoSystem *sys, double tol);
bool mimo_pbh_test(const MimoSystem *sys, double tol);

/* === L5: Controllability indices =============================== */
int  mimo_controllability_indices(const MimoSystem *sys, ControllabilityIndices *indices, double tol);
int  mimo_kronecker_canonical(const MimoSystem *sys, KroneckerCanonical *canon, double tol);

/* === L5: Pole placement algorithms ============================= */
int  mimo_ackermann(const MimoSystem *sys, const PoleSpec *poles, StateFeedbackGain *gain);
int  mimo_bass_gura(const MimoSystem *sys, const PoleSpec *poles, StateFeedbackGain *gain);
int  mimo_direct_canonical(const MimoSystem *sys, const PoleSpec *poles, StateFeedbackGain *gain);
int  mimo_minimum_norm_gain(const MimoSystem *sys, const PoleSpec *poles, StateFeedbackGain *gain);

/* === L5: Verification ========================================== */
int  mimo_verify_cl_poles(const MimoSystem *sys, const StateFeedbackGain *gain, const PoleSpec *poles, double *error);
int  mimo_closed_loop_system(const MimoSystem *sys, const StateFeedbackGain *gain, ClosedLoopSystem *cl);
int  mimo_cl_eigenvalues(const double *Acl, int n, Eigenvalues *eig);
bool mimo_is_closed_loop_stable(const double *Acl, int n, double margin);
int  mimo_precompensator_design(const MimoSystem *sys, StateFeedbackGain *gain);

/* === L5: Characteristic polynomial ============================= */
int  mimo_char_polynomial(const double *A, int n, double *coeffs);
int  mimo_matrix_polynomial(const double *A, int n, const double *c, int d, double *result);
int  mimo_desired_char_poly(const PoleSpec *poles, double *coeffs);
int  mimo_reachability_gramian(const double *A, const double *B, int n, int m, double t, double *Wr);

#endif /* MIMO_PP_CORE_H */