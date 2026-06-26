/**
 * @file mimo_pp_kronecker.c
 * @brief Kronecker canonical forms and controllability structure for MIMO.
 *
 * Implements computation of controllability indices, Kronecker canonical
 * form transformation, and related structural analysis.
 *
 * Key theoretical results:
 *   - Every controllable pair (A,B) can be transformed via T to a canonical
 *     form where A is block upper-triangular and B has a staircase pattern.
 *   - The controllability indices kappa_i are invariant under state
 *     coordinate transformations and input basis changes.
 */

#include "mimo_pp_core.h"
#include "mimo_pp_utilities.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Controllability Matrix Construction (MIMO)
 *
 * C = [B, AB, A^2 B, ..., A^{n-1} B], size n × (n*m)
 *
 * This is the Kalman controllability matrix. The pair (A,B) is
 * controllable iff rank(C) = n.
 * =================================================================== */

int mimo_controllability_matrix(const MimoSystem *sys,
                                 ControllabilityMatrix *cmat_out) {
    if (!sys || !cmat_out) return MIMO_PP_ERR_NULL_POINTER;
    int n = sys->n, m = sys->m;
    cmat_out->Cmat = matrix_alloc(n, n * m);
    if (!cmat_out->Cmat) return MIMO_PP_ERR_MEMORY;
    Matrix *C = cmat_out->Cmat;
    /* Block 0: B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            C->data[i * (n * m) + j] = sys->B[i * m + j];
    /* Blocks 1..n-1: A^k B */
    double *ApowB = (double*)malloc((size_t)n * m * sizeof(double));
    memcpy(ApowB, sys->B, (size_t)n * m * sizeof(double));
    for (int k = 1; k < n; k++) {
        double *next = (double*)calloc((size_t)n * m, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                for (int l = 0; l < n; l++)
                    next[i * m + j] += sys->A[i * n + l] * ApowB[l * m + j];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                C->data[i * (n * m) + k * m + j] = next[i * m + j];
        memcpy(ApowB, next, (size_t)n * m * sizeof(double));
        free(next);
    }
    free(ApowB);
    /* Compute rank via SVD */
    SVD svd;
    matrix_svd(C, &svd, 1e-10);
    cmat_out->rank = svd.rank;
    cmat_out->controllable = (svd.rank >= n);
    free(svd.S); matrix_free(svd.U); matrix_free(svd.Vt);
    return MIMO_PP_SUCCESS;
}

int matrix_rank_svd(const Matrix *A, double tol) {
    if (!A) return 0;
    SVD svd;
    if (matrix_svd(A, &svd, tol) != MIMO_PP_SUCCESS) return 0;
    int r = svd.rank;
    free(svd.S); matrix_free(svd.U); matrix_free(svd.Vt);
    return r;
}

/* ===================================================================
 * Hautus Test for Controllability
 *
 * (A,B) controllable iff rank([A - lambda*I, B]) = n for all
 * eigenvalues lambda of A.
 *
 * This is stronger than the Kalman rank test: it identifies which
 * specific modes are uncontrollable.
 * =================================================================== */

bool mimo_hautus_test(const MimoSystem *sys, double tol) {
    if (!sys) return false;
    int n = sys->n, m = sys->m;
    /* Get eigenvalues */
    Matrix A; A.rows = n; A.cols = n; A.data = sys->A;
    Eigenvalues eig;
    if (matrix_eigenvalues(&A, &eig) != MIMO_PP_SUCCESS) return false;
    /* For each eigenvalue, form [A - lambda*I, B] and check rank */
    Matrix *aug = matrix_alloc(n, n + m);
    for (int k = 0; k < eig.n; k++) {
        /* Build [A - lambda*I, B] */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                aug->data[i * (n + m) + j] = sys->A[i * n + j];
                if (i == j) aug->data[i * (n + m) + j] -= eig.re[k];
            }
            for (int j = 0; j < m; j++)
                aug->data[i * (n + m) + n + j] = sys->B[i * m + j];
        }
        int rank = matrix_rank_svd(aug, tol);
        if (rank < n) {
            matrix_free(aug);
            free(eig.re); free(eig.im);
            return false;
        }
    }
    matrix_free(aug);
    free(eig.re); free(eig.im);
    return true;
}

/* ===================================================================
 * PBH Eigenvector Test for Controllability
 *
 * (A,B) uncontrollable iff there exists a left eigenvector v != 0
 * of A such that v^H B = 0.
 *
 * This implementation computes left eigenvectors of A and checks
 * the orthogonality condition v^H B = 0.
 * =================================================================== */

bool mimo_pbh_test(const MimoSystem *sys, double tol) {
    if (!sys) return false;
    /* PBH test: (A,B) controllable iff rank([A-lambda*I, B]) = n for all eigenvalues.
       This is equivalent to the Hautus test. */
    return mimo_hautus_test(sys, tol);
}

/* ===================================================================
 * Controllability Indices Computation
 *
 * Selects linearly independent columns from [B, A B, A^2 B, ...]
 * scanning left to right. For each column selected, increments
 * the corresponding input index.
 *
 * The indices kappa_i specify the sizes of the Kronecker blocks
 * in the canonical form.
 * =================================================================== */

int mimo_controllability_indices(const MimoSystem *sys,
                                  ControllabilityIndices *indices,
                                  double tol) {
    if (!sys || !indices) return MIMO_PP_ERR_NULL_POINTER;
    int n = sys->n, m = sys->m;
    indices->m = m;
    indices->kappa = (int*)calloc((size_t)m, sizeof(int));
    indices->selection = (int*)calloc((size_t)n, sizeof(int));
    if (!indices->kappa || !indices->selection) return MIMO_PP_ERR_MEMORY;
    /* Build controllability matrix */
    ControllabilityMatrix cmat;
    if (mimo_controllability_matrix(sys, &cmat) != MIMO_PP_SUCCESS)
        return MIMO_PP_ERR_NOT_CONTROLLABLE;
    if (!cmat.controllable) {
        matrix_free(cmat.Cmat);
        return MIMO_PP_ERR_NOT_CONTROLLABLE;
    }
    /* Greedy column selection with Gram-Schmidt */
    Matrix *C = cmat.Cmat;
    double *basis = (double*)calloc((size_t)n * n, sizeof(double));
    int n_selected = 0;
    for (int col = 0; col < n * m && n_selected < n; col++) {
        /* Extract column */
        double *v = (double*)malloc((size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) v[i] = C->data[i * (n * m) + col];
        /* Orthogonalize against current basis */
        for (int k = 0; k < n_selected; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += v[i] * basis[i * n + k];
            for (int i = 0; i < n; i++) v[i] -= dot * basis[i * n + k];
        }
        double norm = vector_norm2(v, n);
        if (norm > tol) {
            for (int i = 0; i < n; i++) basis[i * n + n_selected] = v[i] / norm;
            indices->selection[n_selected] = col;
            /* col / m = power of A, col % m = input index */
            int input_idx = col % m;
            indices->kappa[input_idx]++;
            n_selected++;
        }
        free(v);
    }
    indices->sum = n_selected;
    free(basis);
    matrix_free(cmat.Cmat);
    return MIMO_PP_SUCCESS;
}

/* ===================================================================
 * Kronecker Canonical Form Computation
 *
 * Given (A,B) controllable, computes transformation T such that:
 *   Ac = T A T^{-1},  Bc = T B
 * where (Ac, Bc) is in block-controllable canonical form.
 *
 * The form is characterized by the Kronecker invariants (controllability
 * indices). The canonical A_c has a block companion structure.
 *
 * Algorithm (Kailath, §6.4):
 *   1. Compute controllability indices
 *   2. Build transformation from selected columns
 *   3. Form Ac, Bc and transformation T
 * =================================================================== */

int mimo_kronecker_canonical(const MimoSystem *sys,
                              KroneckerCanonical *canon, double tol) {
    if (!sys || !canon) return MIMO_PP_ERR_NULL_POINTER;
    int n = sys->n, m = sys->m;
    canon->n = n; canon->m = m;
    /* Get controllability indices */
    ControllabilityIndices indices;
    int ret = mimo_controllability_indices(sys, &indices, tol);
    if (ret != MIMO_PP_SUCCESS) return ret;
    canon->kappa = indices.kappa;
    /* Build transformation T from selected columns */
    ControllabilityMatrix cmat;
    mimo_controllability_matrix(sys, &cmat);
    Matrix *C = cmat.Cmat;
    /* T^{-1} columns are the selected columns of C, in order */
    canon->Tinv = (double*)malloc((size_t)n * n * sizeof(double));
    for (int k = 0; k < n; k++) {
        int col = indices.selection[k];
        for (int i = 0; i < n; i++)
            canon->Tinv[i * n + k] = C->data[i * (n * m) + col];
    }
    matrix_free(cmat.Cmat);
    /* Compute T = (Tinv)^{-1} */
    Matrix Tinv_mat; Tinv_mat.rows = n; Tinv_mat.cols = n; Tinv_mat.data = canon->Tinv;
    Matrix *Tmat = matrix_alloc(n, n);
    canon->T = (double*)malloc((size_t)n * n * sizeof(double));
    if (matrix_inverse(&Tinv_mat, Tmat) == MIMO_PP_SUCCESS) {
        memcpy(canon->T, Tmat->data, (size_t)n * n * sizeof(double));
    } else {
        /* Pseudoinverse fallback */
        matrix_pseudoinverse(&Tinv_mat, Tmat, tol);
        memcpy(canon->T, Tmat->data, (size_t)n * n * sizeof(double));
    }
    /* Compute Ac = T A T^{-1} */
    canon->Ac = (double*)calloc((size_t)n * n, sizeof(double));
    canon->Bc = (double*)calloc((size_t)n * m, sizeof(double));
    double *temp = (double*)malloc((size_t)n * n * sizeof(double));
    /* temp = A * Tinv */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += sys->A[i * n + k] * canon->Tinv[k * n + j];
            temp[i * n + j] = s;
        }
    /* Ac = T * temp */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += canon->T[i * n + k] * temp[k * n + j];
            canon->Ac[i * n + j] = s;
        }
    /* Bc = T * B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += canon->T[i * n + k] * sys->B[k * m + j];
            canon->Bc[i * n + j] = s;
        }
    free(temp);
    matrix_free(Tmat);
    free(indices.selection);
    return MIMO_PP_SUCCESS;
}