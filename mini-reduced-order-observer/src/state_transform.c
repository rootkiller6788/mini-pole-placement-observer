/**
 * @file state_transform.c
 * @brief State coordinate transformations for reduced-order observer design
 * @module mini-reduced-order-observer
 *
 * Knowledge coverage:
 *   L1: CoordinateTransform create/free, partition extraction
 *   L2: Separation of measured/unmeasured states via similarity
 *   L3: QR decomposition, basis completion, nullspace computation
 *   L4: Invariance of eigenvalues and observability under similarity
 *   L5: Observer canonical form transformation
 *
 * The core problem: given C (p×n) with full row rank, find T such that
 * C * T^{-1} = [I_p  0]. This separates the system into measured and
 * unmeasured substates, enabling reduced-order observer design.
 *
 * Reference: Luenberger (1967, 1971), Chen (2013), Kailath (1980)
 */

#include "state_transform.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* =========================================================================
 * L1: Coordinate Transform Lifecycle
 * ========================================================================= */

void ro_coordinate_transform_free(CoordinateTransform *ct) {
    if (!ct) return;
    ro_matrix_free(ct->T);
    ro_matrix_free(ct->T_inv);
    ro_matrix_free(ct->A_bar);
    ro_matrix_free(ct->B_bar);
    ro_matrix_free(ct->C_bar);
    free(ct);
}

void ro_state_partition_free(StatePartition *sp) {
    if (!sp) return;
    ro_matrix_free(sp->A11);
    ro_matrix_free(sp->A12);
    ro_matrix_free(sp->A21);
    ro_matrix_free(sp->A22);
    ro_matrix_free(sp->B1);
    ro_matrix_free(sp->B2);
    ro_matrix_free(sp->C1);
    ro_matrix_free(sp->C2);
    free(sp);
}

void ro_state_partition_print(const StatePartition *sp) {
    if (!sp) { printf("StatePartition = NULL\n"); return; }
    printf("StatePartition: n=%d, p=%d, m=%d\n", sp->n, sp->p, sp->m);
    ro_matrix_print(sp->A11, "  A11");
    ro_matrix_print(sp->A12, "  A12");
    ro_matrix_print(sp->A21, "  A21");
    ro_matrix_print(sp->A22, "  A22");
    ro_matrix_print(sp->B1, "  B1");
    ro_matrix_print(sp->B2, "  B2");
}

/* =========================================================================
 * L2: Similarity Transformation
 * ========================================================================= */

bool ro_is_invertible(const RO_Matrix *T, double tol) {
    if (!T || T->rows != T->cols) return false;
    double d = ro_matrix_det(T);
    return fabs(d) > tol;
}

bool ro_similarity_transform(const RO_Matrix *A, const RO_Matrix *B,
                             const RO_Matrix *C, const RO_Matrix *T,
                             RO_Matrix **A_bar, RO_Matrix **B_bar,
                             RO_Matrix **C_bar) {
    if (!A || !B || !C || !T || !A_bar || !B_bar || !C_bar) return false;
    if (A->rows != A->cols || T->rows != T->cols || A->rows != T->rows) return false;
    if (B->rows != A->rows || C->cols != A->rows) return false;

    RO_Matrix *T_inv = ro_matrix_inverse(T);
    if (!T_inv) return false;

    /* A_bar = T * A * T_inv */
    RO_Matrix *TA = ro_matrix_mult(T, A);
    if (!TA) { ro_matrix_free(T_inv); return false; }
    *A_bar = ro_matrix_mult(TA, T_inv);
    ro_matrix_free(TA);
    if (!*A_bar) { ro_matrix_free(T_inv); return false; }

    /* B_bar = T * B */
    *B_bar = ro_matrix_mult(T, B);
    if (!*B_bar) { ro_matrix_free(T_inv); ro_matrix_free(*A_bar); return false; }

    /* C_bar = C * T_inv */
    *C_bar = ro_matrix_mult(C, T_inv);
    ro_matrix_free(T_inv);
    if (!*C_bar) { ro_matrix_free(*A_bar); ro_matrix_free(*B_bar); return false; }

    return true;
}

/* =========================================================================
 * L3: QR-Based Separation Transformation
 * ========================================================================= */

/**
 * @brief Compute QR decomposition using modified Gram-Schmidt.
 * Q is (m×n), R is (n×n) for an m×n matrix (m ≥ n).
 * Returns Q and R, caller frees both.
 */
static bool qr_decompose_mgs(const RO_Matrix *A, RO_Matrix **Q, RO_Matrix **R) {
    int m = A->rows;
    int n = A->cols;
    if (m < n) return false;

    /* Initialize Q as copy of A, R as zero */
    *Q = ro_matrix_create_copy(A);
    *R = ro_matrix_create_zero(n, n);
    if (!*Q || !*R) { ro_matrix_free(*Q); ro_matrix_free(*R); return false; }

    for (int k = 0; k < n; k++) {
        /* Compute norm of column k */
        double norm = 0.0;
        for (int i = 0; i < m; i++) {
            norm += (*Q)->data[i * n + k] * (*Q)->data[i * n + k];
        }
        norm = sqrt(norm);
        if (norm < 1e-14) {
            (*R)->data[k * n + k] = 0.0;
            continue;
        }
        (*R)->data[k * n + k] = norm;

        /* Normalize column k */
        for (int i = 0; i < m; i++) {
            (*Q)->data[i * n + k] /= norm;
        }

        /* Orthogonalize remaining columns */
        for (int j = k + 1; j < n; j++) {
            double dot = 0.0;
            for (int i = 0; i < m; i++) {
                dot += (*Q)->data[i * n + k] * (*Q)->data[i * n + j];
            }
            (*R)->data[k * n + j] = dot;
            for (int i = 0; i < m; i++) {
                (*Q)->data[i * n + j] -= dot * (*Q)->data[i * n + k];
            }
        }
    }
    return true;
}

CoordinateTransform* ro_find_separation_transform_qr(const RO_Matrix *C, int n, int p) {
    if (!C || C->rows != p || C->cols != n || p > n) return NULL;

    /* QR factorization of C' (n×p matrix) */
    RO_Matrix *Ct = ro_matrix_transpose(C);
    if (!Ct) return NULL;

    RO_Matrix *Q, *R;
    if (!qr_decompose_mgs(Ct, &Q, &R)) {
        ro_matrix_free(Ct);
        return NULL;
    }
    ro_matrix_free(Ct);

    /* C' = Q * R where Q is n×p, R is p×p
       C = R' * Q'
       We need T such that C*T^{-1} = [I_p  0]
       T = Q' gives C*T^{-1} = C*Q = R'*Q'*Q = R' (since Q'Q = I)
       Then T^{-1} = [R'^{-1}*C; N] but we construct T differently.

       Actually, T = [C; N] where N completes the basis.
       Let V = Q (n×p) spans column space of C'
       Choose W (n×(n-p)) to complete: W'*V = 0
       Then T^{-1} = [V  W]^{-1}?  No...

       Simpler approach: T = [C; D] where D picks n-p independent rows
       to make T invertible. */

    /* Build T^{-1} directly. Since we have Q (n×p) whose columns span range(C'),
       we set the first p columns of T^{-1} to be Q.
       The remaining n-p columns must complete the basis. */

    /* Build T_inv = [Q  W] where W is nullspace of C */
    CoordinateTransform *ct = (CoordinateTransform*)calloc(1, sizeof(CoordinateTransform));
    if (!ct) { ro_matrix_free(Q); ro_matrix_free(R); return NULL; }

    ct->T_inv = ro_matrix_create(n, n);
    if (!ct->T_inv) { ro_matrix_free(Q); ro_matrix_free(R); free(ct); return NULL; }

    /* First p columns of T_inv: Q */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < p; j++) {
            ct->T_inv->data[i * n + j] = Q->data[i * p + j];
        }
    }

    /* Complete with nullspace basis */
    /* Find n-p vectors orthogonal to all rows of C */
    /* Use: pick vectors that are not in span of C' rows */
    int col = p;
    /* Simple approach: use identity columns and Gram-Schmidt */
    for (int j = 0; j < n && col < n; j++) {
        /* Candidate: e_j */
        double *v = (double*)calloc((size_t)n, sizeof(double));
        v[j] = 1.0;

        /* Subtract projection onto C rows */
        for (int r = 0; r < p; r++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += C->data[r * n + i] * v[i];
            for (int i = 0; i < n; i++) v[i] -= dot * C->data[r * n + i];
        }
        /* Subtract projection onto already-chosen columns */
        for (int c = 0; c < col; c++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += ct->T_inv->data[i * n + c] * v[i];
            for (int i = 0; i < n; i++) v[i] -= dot * ct->T_inv->data[i * n + c];
        }

        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += v[i] * v[i];
        norm = sqrt(norm);
        if (norm > 1e-10) {
            for (int i = 0; i < n; i++) ct->T_inv->data[i * n + col] = v[i] / norm;
            col++;
        }
        free(v);
    }

    ro_matrix_free(Q);
    ro_matrix_free(R);

    if (col < n) {
        ro_coordinate_transform_free(ct);
        return NULL;
    }

    /* Compute T */
    ct->T = ro_matrix_inverse(ct->T_inv);
    if (!ct->T) { ro_coordinate_transform_free(ct); return NULL; }

    ct->is_valid = true;
    return ct;
}

/* =========================================================================
 * L3: Basis-Completion Separation Transform
 * ========================================================================= */

CoordinateTransform* ro_find_separation_transform_basis(const RO_Matrix *C, int n, int p) {
    if (!C || C->rows != p || C->cols != n || p > n) return NULL;
    if (!ro_is_observable(NULL, C)) return NULL; /* Check full row rank */

    CoordinateTransform *ct = (CoordinateTransform*)calloc(1, sizeof(CoordinateTransform));
    if (!ct) return NULL;

    /* Build T = [C_perm; N] where C_perm picks p independent rows of C
       and N spans the orthogonal complement */
    ct->T = ro_matrix_create(n, n);
    if (!ct->T) { free(ct); return NULL; }

    /* First p rows of T: independent rows of C (use QR with pivoting to find them) */
    /* Simple: copy C into first p rows */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < n; j++) {
            ct->T->data[i * n + j] = C->data[i * n + j];
        }
    }

    /* Complete remaining n-p rows to make T invertible */
    int row = p;
    for (int j = 0; j < n && row < n; j++) {
        double *v = (double*)calloc((size_t)n, sizeof(double));
        v[j] = 1.0;
        /* Orthogonalize against existing rows */
        for (int r = 0; r < row; r++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += ct->T->data[r * n + i] * v[i];
            for (int i = 0; i < n; i++) v[i] -= dot * ct->T->data[r * n + i];
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += v[i] * v[i];
        norm = sqrt(norm);
        if (norm > 1e-10) {
            for (int i = 0; i < n; i++) ct->T->data[row * n + i] = v[i] / norm;
            row++;
        }
        free(v);
    }

    if (row < n) { ro_coordinate_transform_free(ct); return NULL; }

    ct->T_inv = ro_matrix_inverse(ct->T);
    if (!ct->T_inv) { ro_coordinate_transform_free(ct); return NULL; }
    ct->is_valid = true;
    return ct;
}

/**
 * @brief General separation transformation: try QR method first, fall back to basis.
 */
CoordinateTransform* ro_find_separation_transform(const RO_Matrix *C, int n, int p) {
    CoordinateTransform *ct = ro_find_separation_transform_qr(C, n, p);
    if (!ct) ct = ro_find_separation_transform_basis(C, n, p);
    return ct;
}

/* =========================================================================
 * L3: State Partition Extraction
 * ========================================================================= */

StatePartition* ro_extract_state_partition(const RO_Matrix *A_bar,
                                           const RO_Matrix *B_bar,
                                           int n, int p, int m) {
    if (!A_bar || !B_bar || A_bar->rows != n || A_bar->cols != n) return NULL;
    if (B_bar->rows != n || B_bar->cols != m) return NULL;
    int np = n - p;

    StatePartition *sp = (StatePartition*)calloc(1, sizeof(StatePartition));
    if (!sp) return NULL;
    sp->n = n; sp->p = p; sp->m = m;

    sp->A11 = ro_matrix_create(p, p);
    sp->A12 = ro_matrix_create(p, np);
    sp->A21 = ro_matrix_create(np, p);
    sp->A22 = ro_matrix_create(np, np);
    sp->B1  = ro_matrix_create(p, m);
    sp->B2  = ro_matrix_create(np, m);
    sp->C1  = ro_matrix_create_identity(p);
    sp->C2  = ro_matrix_create_zero(p, np);

    if (!sp->A11 || !sp->A12 || !sp->A21 || !sp->A22 ||
        !sp->B1 || !sp->B2 || !sp->C1 || !sp->C2) {
        ro_state_partition_free(sp); return NULL;
    }

    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++)
            sp->A11->data[i * p + j] = A_bar->data[i * n + j];
        for (int j = 0; j < np; j++)
            sp->A12->data[i * np + j] = A_bar->data[i * n + (p + j)];
        for (int j = 0; j < m; j++)
            sp->B1->data[i * m + j] = B_bar->data[i * m + j];
    }
    for (int i = 0; i < np; i++) {
        for (int j = 0; j < p; j++)
            sp->A21->data[i * p + j] = A_bar->data[(p + i) * n + j];
        for (int j = 0; j < np; j++)
            sp->A22->data[i * np + j] = A_bar->data[(p + i) * n + (p + j)];
        for (int j = 0; j < m; j++)
            sp->B2->data[i * m + j] = B_bar->data[(p + i) * m + j];
    }

    return sp;
}

/* =========================================================================
 * L4: Invariance Verification
 * ========================================================================= */

double ro_verify_eigenvalue_invariance(const RO_Matrix *A, const RO_Matrix *A_bar,
                                       double tol) {
    (void)tol; /* Used as tolerance parameter for future matching refinement */
    if (!A || !A_bar || A->rows != A_bar->rows) return INFINITY;
    int n = A->rows;
    double *realA  = (double*)malloc((size_t)n * sizeof(double));
    double *imagA  = (double*)malloc((size_t)n * sizeof(double));
    double *realAb = (double*)malloc((size_t)n * sizeof(double));
    double *imagAb = (double*)malloc((size_t)n * sizeof(double));

    if (!realA || !imagA || !realAb || !imagAb) {
        free(realA); free(imagA); free(realAb); free(imagAb);
        return INFINITY;
    }

    if (ro_matrix_eigenvalues(A, realA, imagA) != 0 ||
        ro_matrix_eigenvalues(A_bar, realAb, imagAb) != 0) {
        free(realA); free(imagA); free(realAb); free(imagAb);
        return INFINITY;
    }

    /* Simple matching: for each eigenvalue of A, find closest in A_bar */
    double max_diff = 0.0;
    bool *used = (bool*)calloc((size_t)n, sizeof(bool));
    if (!used) { free(realA); free(imagA); free(realAb); free(imagAb); return INFINITY; }

    for (int i = 0; i < n; i++) {
        double min_dist = INFINITY;
        int best_j = -1;
        for (int j = 0; j < n; j++) {
            if (used[j]) continue;
            double dx = realA[i] - realAb[j];
            double dy = imagA[i] - imagAb[j];
            double dist = sqrt(dx*dx + dy*dy);
            if (dist < min_dist) { min_dist = dist; best_j = j; }
        }
        if (best_j >= 0) {
            used[best_j] = true;
            if (min_dist > max_diff) max_diff = min_dist;
        }
    }

    free(realA); free(imagA); free(realAb); free(imagAb); free(used);
    return max_diff;
}

bool ro_verify_observability_invariance(const RO_Matrix *A, const RO_Matrix *C,
                                        const RO_Matrix *A_bar, const RO_Matrix *C_bar) {
    RO_Matrix *O1 = ro_observability_matrix(A, C);
    RO_Matrix *O2 = ro_observability_matrix(A_bar, C_bar);
    int r1 = O1 ? ro_matrix_rank(O1) : -1;
    int r2 = O2 ? ro_matrix_rank(O2) : -1;
    ro_matrix_free(O1);
    ro_matrix_free(O2);
    return (r1 >= 0 && r2 >= 0 && r1 == r2);
}

/* =========================================================================
 * L5: Observer Companion Form
 * ========================================================================= */

bool ro_to_observer_companion_form(const RO_Matrix *A22, const RO_Matrix *A12,
                                   RO_Matrix **A22_obs, RO_Matrix **A12_obs,
                                   RO_Matrix **P) {
    if (!A22 || !A12 || !A22_obs || !A12_obs || !P) return false;
    int n = A22->rows;
    /* Compute observability matrix O of (A22, A12) */
    RO_Matrix *O = ro_observability_matrix(A22, A12);
    if (!O) return false;
    if (ro_matrix_rank(O) < n) { ro_matrix_free(O); return false; }

    /* P^{-1} = O (first n independent rows) */
    *P = ro_matrix_create(n, n);
    if (!*P) { ro_matrix_free(O); return false; }
    /* Take first n rows of O as P^{-1}, then P = (P^{-1})^{-1} */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            (*P)->data[i * n + j] = O->data[i * O->cols + j];
        }
    }
    ro_matrix_free(O);

    RO_Matrix *P_inv = ro_matrix_inverse(*P);
    if (!P_inv) { ro_matrix_free(*P); *P = NULL; return false; }

    /* A22_obs = P * A22 * P^{-1} */
    RO_Matrix *PA = ro_matrix_mult(*P, A22);
    *A22_obs = PA ? ro_matrix_mult(PA, P_inv) : NULL;
    ro_matrix_free(PA);

    /* A12_obs = A12 * P^{-1} */
    *A12_obs = ro_matrix_mult(A12, P_inv);
    ro_matrix_free(P_inv);

    if (!*A22_obs || !*A12_obs) {
        ro_matrix_free(*A22_obs); *A22_obs = NULL;
        ro_matrix_free(*A12_obs); *A12_obs = NULL;
        ro_matrix_free(*P); *P = NULL;
        return false;
    }
    return true;
}

bool ro_to_block_observable_form(const RO_Matrix *A, const RO_Matrix *C,
                                 RO_Matrix **A_obs, RO_Matrix **C_obs,
                                 RO_Matrix **T) {
    if (!A || !C || A->rows != A->cols || C->rows > A->rows || C->cols != A->rows)
        return false;
    int n = A->rows;
    int p = C->rows;

    CoordinateTransform *ct = ro_find_separation_transform(C, n, p);
    if (!ct) return false;

    bool ok = ro_similarity_transform(A, NULL, C, ct->T, A_obs, NULL, C_obs);
    if (ok && T) *T = ro_matrix_create_copy(ct->T);

    ro_coordinate_transform_free(ct);
    return ok;
}

bool ro_reconstruct_full_state(const RO_Matrix *T_inv,
                               const RO_Vector *y,
                               const RO_Vector *x2_hat,
                               RO_Vector **x_hat) {
    if (!T_inv || !y || !x2_hat || !x_hat) return false;
    int n = T_inv->rows;
    int p = y->size;
    int np = x2_hat->size;
    if (n != p + np) return false;

    /* Build combined vector [y; x2_hat] */
    double *combined = (double*)malloc((size_t)n * sizeof(double));
    if (!combined) return false;
    for (int i = 0; i < p; i++) combined[i] = y->data[i];
    for (int i = 0; i < np; i++) combined[p + i] = x2_hat->data[i];

    *x_hat = ro_vector_create(n);
    if (!*x_hat) { free(combined); return false; }

    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            sum += T_inv->data[i * n + j] * combined[j];
        }
        (*x_hat)->data[i] = sum;
    }

    free(combined);
    return true;
}
