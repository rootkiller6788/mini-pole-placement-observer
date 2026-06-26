/**
 * @file observer_gain.c
 * @brief Observer gain design — dual Ackermann, Bass-Gura, charpoly, Sylvester, MIMO
 * @module mini-full-order-observer
 *
 * Knowledge coverage:
 *   L2: Duality principle implementation
 *   L4: Dual Wonham theorem verification
 *   L5: Dual Ackermann, dual Bass-Gura, charpoly matching,
 *       Sylvester method, spectral assignment, MIMO dyadic, robust MIMO
 *   L8: Condition number optimization
 *
 * Reference: Luenberger (1971), Wonham (1979), Kailath (1980), Ogata (2010)
 *            Kautsky, Nichols & Van Dooren (IEEE TAC, 1985)
 */

#include "observer_gain.h"
#include "matrix_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L2/L5: Dual Ackermann Formula for Observer Gain
 * ========================================================================= */

int observer_gain_dual_ackermann(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    if (!matrix_is_square(A) || C->cols != n) return -1;
    if (L->rows != n || L->cols != p) return -1;

    /* Check observability first (dual controllability) */
    if (!is_observable(A, C, 1e-10)) return -1;

    if (p == 1) {
        /* SISO case: C is 1 x n (row vector). Direct dual Ackermann. */
        Matrix *AT = matrix_create(n, n);
        Matrix *CT_vec = matrix_create(n, 1);
        if (!AT || !CT_vec) {
            matrix_free(AT); matrix_free(CT_vec); return -1;
        }

        matrix_transpose(A, AT);
        for (int i = 0; i < n; i++) CT_vec->data[i] = C->data[i];

        /* Compute K for dual system via Ackermann */
        /* K = e_n^T * C_dual^{-1} * p_desired(A^T) where C_dual = dual controllability matrix */

        /* Step 1: Build dual controllability matrix */
        Matrix *C_dual = matrix_create(n, n);
        if (!C_dual) {
            matrix_free(AT); matrix_free(CT_vec); return -1;
        }
        dual_controllability_matrix(A, C, C_dual);

        /* Step 2: Invert C_dual */
        Matrix *C_dual_inv = matrix_create(n, n);
        Matrix *C_dual_copy = matrix_create_copy(C_dual);
        if (matrix_inverse(C_dual_copy, C_dual_inv) != 0) {
            matrix_free(AT); matrix_free(CT_vec); matrix_free(C_dual);
            matrix_free(C_dual_inv); matrix_free(C_dual_copy); return -1;
        }

        /* Step 3: Compute desired characteristic polynomial */
        double *coeffs_desired = (double *)malloc((size_t)(n + 1) * sizeof(double));
        double *poly_re = (double *)malloc((size_t)(n + 1) * sizeof(double));
        double *poly_im = (double *)malloc((size_t)(n + 1) * sizeof(double));
        if (!coeffs_desired || !poly_re || !poly_im) {
            free(coeffs_desired); free(poly_re); free(poly_im);
            matrix_free(AT); matrix_free(CT_vec); matrix_free(C_dual);
            matrix_free(C_dual_inv); matrix_free(C_dual_copy); return -1;
        }

        /* Initialize: (s - lambda_1)*(s - lambda_2)*... = s^n + a_1*s^{n-1} + ... + a_n */
        for (int i = 0; i <= n; i++) { poly_re[i] = 0.0; poly_im[i] = 0.0; }
        poly_re[0] = 1.0;

        for (int k = 0; k < n; k++) {
            double pr = poles[k].real, pi = poles[k].imag;
            for (int i = k + 1; i >= 1; i--) {
                poly_re[i] += poly_re[i-1] * (-pr) + poly_im[i-1] * pi;
                poly_im[i] += poly_im[i-1] * (-pr) - poly_re[i-1] * pi;
            }
            poly_re[0] = poly_re[0]; /* stays 1.0 */
        }

        for (int i = 0; i <= n; i++) coeffs_desired[i] = poly_re[i];

        /* Step 4: Evaluate p_desired(A^T) */
        Matrix *p_AT = matrix_create(n, n);
        matrix_poly_eval(AT, coeffs_desired, n, p_AT);

        /* Step 5: K = e_n^T * C_dual^{-1} * p_AT (last row of C_dual^{-1}) * p_AT */
        Matrix *K_row = matrix_create(1, n); /* Will hold the last row of C_dual^{-1} */
        for (int j = 0; j < n; j++)
            K_row->data[j] = C_dual_inv->data[(n - 1) * n + j];

        /* Multiply: K * p_AT (K is 1 x n, p_AT is n x n) */
        Matrix *K_result = matrix_create(1, n);
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += K_row->data[k] * p_AT->data[k * n + j];
            K_result->data[j] = sum;
        }

        /* L = K_result^T */
        for (int i = 0; i < n; i++)
            L->data[i] = K_result->data[i];

        free(coeffs_desired); free(poly_re); free(poly_im);
        matrix_free(AT); matrix_free(CT_vec); matrix_free(C_dual);
        matrix_free(C_dual_inv); matrix_free(C_dual_copy);
        matrix_free(p_AT); matrix_free(K_row); matrix_free(K_result);
        return 0;
    } else {
        /* MIMO: use dyadic reduction */
        return observer_gain_mimo_dyadic(A, C, poles, L);
    }
}

/* =========================================================================
 * L5: Dual Bass-Gura Formula
 * ========================================================================= */

int observer_gain_dual_bass_gura(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows;

    if (!is_observable(A, C, 1e-10)) return -1;

    /* Bass-Gura for dual system:
     * 1. Compute open-loop characteristic poly of A^T: a_open(s)
     * 2. Compute desired characteristic poly: a_desired(s)
     * 3. Compute dual controllability matrix C_dual
     * 4. Form transformation to controller canonical form
     * 5. Compute controller gains in canonical form
     * 6. Transform back: K = (a_open - a_desired) * T^{-1}
     * 7. L = K^T
     */

    Matrix *AT = matrix_create(n, n);
    matrix_transpose(A, AT);

    /* Open-loop characteristic polynomial of AT (= of A) */
    double *a_open = (double *)malloc((size_t)(n + 1) * sizeof(double));
    Matrix *AT_copy = matrix_create_copy(AT);
    matrix_charpoly(AT_copy, a_open);
    matrix_free(AT_copy);

    /* Desired characteristic polynomial */
    double *a_desired = (double *)malloc((size_t)(n + 1) * sizeof(double));
    double *poly_re = (double *)calloc((size_t)(n + 1), sizeof(double));
    poly_re[0] = 1.0;
    for (int k = 0; k < n; k++) {
        double pr = poles[k].real;
        /* Simple: assume real poles for Bass-Gura */
        for (int i = k + 1; i >= 1; i--)
            poly_re[i] = poly_re[i] - pr * poly_re[i-1];
    }
    for (int i = 0; i <= n; i++) a_desired[i] = poly_re[i];
    free(poly_re);

    /* Gain vector in canonical coordinates: g_i = a_open[i] - a_desired[i] (i=1..n) */
    /* Actually: g = [a_n - alpha_n, a_{n-1} - alpha_{n-1}, ..., a_1 - alpha_1] */
    double *g_canon = (double *)malloc((size_t)n * sizeof(double));
    for (int i = 1; i <= n; i++)
        g_canon[i-1] = a_open[i] - a_desired[i];

    /* Compute dual controllability matrix */
    Matrix *C_dual = matrix_create(n, n);
    if (C_dual->cols != n && C_dual->rows != n) {
        /* Adjust: dual_controllability_matrix returns n x n*p */
    }
    dual_controllability_matrix(A, C, C_dual);

    /* For SISO observer (p=1), C_dual is n x n */
    Matrix *T = matrix_create_copy(C_dual); /* The canonical transformation */
    Matrix *T_inv = matrix_create(n, n);
    if (matrix_inverse(T, T_inv) != 0) {
        matrix_free(T); matrix_free(T_inv); matrix_free(AT);
        free(a_open); free(a_desired); free(g_canon); matrix_free(C_dual);
        return -1;
    }

    /* L = T^{-T} * g^T => Actually, need to transform back properly */
    /* For SISO: K_dual = g_canon * T^{-1} */
    Matrix *K_dual = matrix_create(1, n);
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < n; k++)
            sum += g_canon[k] * T_inv->data[k * n + j];
        K_dual->data[j] = sum;
    }

    /* L = K_dual^T */
    for (int i = 0; i < n; i++)
        L->data[i] = K_dual->data[i];

    matrix_free(T); matrix_free(T_inv); matrix_free(AT);
    free(a_open); free(a_desired); free(g_canon);
    matrix_free(C_dual); matrix_free(K_dual);
    return 0;
}

/* =========================================================================
 * L5: Characteristic Polynomial Matching
 * ========================================================================= */

int observer_gain_charpoly_match(const Matrix *A, const Matrix *C,
                                  const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    if (p != 1 || L->cols != 1) {
        /* MIMO: fall back to other methods */
        return observer_gain_mimo_dyadic(A, C, poles, L);
    }

    /* Build the linear system for L:
     * For p=1, det(sI - A + L*C) is affine in L.
     * Equate coefficients with desired polynomial.
     * This yields an n x n linear system.
     */

    /* Compute open-loop characteristic polynomial */
    double *a_open = (double *)malloc((size_t)(n + 1) * sizeof(double));
    Matrix *A_copy = matrix_create_copy(A);
    matrix_charpoly(A_copy, a_open);
    matrix_free(A_copy);

    /* Compute desired polynomial */
    double *poly_re = (double *)calloc((size_t)(n + 1), sizeof(double));
    double *poly_im = (double *)calloc((size_t)(n + 1), sizeof(double));
    poly_re[0] = 1.0;
    for (int k = 0; k < n; k++) {
        double pr = poles[k].real, pi = poles[k].imag;
        for (int i = k + 1; i >= 1; i--) {
            poly_re[i] += poly_re[i-1] * (-pr) + poly_im[i-1] * pi;
            poly_im[i] += poly_im[i-1] * (-pr) - poly_re[i-1] * pi;
        }
    }

    /* Difference vector: d_i = a_open[i] - poly_re[i] */
    double *d = (double *)malloc((size_t)n * sizeof(double));
    for (int i = 1; i <= n; i++)
        d[i-1] = a_open[i] - poly_re[i];

    /* Build coefficient matrix M and solve M * L = d
     * The relationship between L and closed-loop coefficients is linear.
     * Using observer canonical form: transform (A,C) -> (A_o, C_o)
     * where C_o = [1 0 ... 0] (1 x n) and A_o is companion.
     * Then L in original coordinates = T * L_canonical.
     * In canonical form: d_i = l_i (directly!).
     */
    Matrix *A_o = matrix_create(n, n);
    Matrix *C_o = matrix_create(1, n);
    Matrix *T = matrix_create(n, n);

    if (observable_canonical_form(A, C, A_o, C_o, T) == 0) {
        /* L in canonical form is directly d */
        Matrix *L_canon = matrix_create(n, 1);
        for (int i = 0; i < n; i++) L_canon->data[i] = d[i];

        /* Transform back: L = T * L_canon */
        matrix_multiply(T, L_canon, L);
        matrix_free(L_canon);
    } else {
        /* Fall back to dual Ackermann */
        observer_gain_dual_ackermann(A, C, poles, L);
    }

    matrix_free(A_o); matrix_free(C_o); matrix_free(T);
    free(a_open); free(poly_re); free(poly_im); free(d);
    return 0;
}

/* =========================================================================
 * L5: Sylvester Equation Method
 * ========================================================================= */

int observer_gain_sylvester(const Matrix *A, const Matrix *C,
                             const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    /* Build Lambda = diag(poles) */
    Matrix *Lambda = matrix_create(n, n);
    matrix_fill(Lambda, 0.0);
    for (int i = 0; i < n; i++) Lambda->data[i * n + i] = poles[i].real;

    /* Choose random G such that (Lambda, G) observable */
    Matrix *G = matrix_create(1, n);
    for (int j = 0; j < n; j++) G->data[j] = 0.5 + 0.1 * (double)j;

    /* Solve A*X - X*Lambda = L*C*X via iterative method:
     * 1. Initialize X randomly
     * 2. Solve for L given X: L = (A*X - X*Lambda) * inv(C*X) for SISO
     * 3. Update X via Sylvester equation with current L
     */
    Matrix *X = matrix_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            X->data[i * n + j] = 0.5 + 0.01 * (double)(i + j);

    Matrix *AX = matrix_create(n, n);
    Matrix *XLambda = matrix_create(n, n);
    Matrix *CX = matrix_create(p, n);

    for (int iter = 0; iter < 20; iter++) {
        matrix_multiply(A, X, AX);
        matrix_multiply(X, Lambda, XLambda);
        /* residual = AX - X*Lambda */
        matrix_subtract(AX, XLambda, AX);
        /* L = residual * inv(C*X) for SISO */
        if (p == 1) {
            matrix_multiply(C, X, CX);
            double cx_norm = vector_norm_l2((Vector *)CX);
            if (cx_norm > 1e-10) {
                for (int i = 0; i < n; i++) {
                    double sum = 0.0;
                    for (int j = 0; j < n; j++)
                        sum += AX->data[i * n + j] * CX->data[j];
                    L->data[i] = sum / (cx_norm * cx_norm);
                }
            }
        }
        /* Convergence check: ||AX - X*Lambda - L*C*X|| */
        Matrix *LCX = matrix_create(n, n);
        matrix_multiply(L, C, LCX);
        matrix_multiply(LCX, X, LCX);
        Matrix *res = matrix_create(n, n);
        matrix_multiply(A, X, res);
        matrix_subtract(res, XLambda, res);
        matrix_subtract(res, LCX, res);
        double err = matrix_norm_frobenius(res);
        matrix_free(LCX); matrix_free(res);
        if (err < 1e-8) break;
    }

    matrix_free(X); matrix_free(AX); matrix_free(XLambda);
    matrix_free(CX); matrix_free(Lambda); matrix_free(G);
    return 0;
}

/* =========================================================================
 * L5: Spectral (Eigenstructure) Assignment
 * ========================================================================= */

int observer_gain_spectral(const Matrix *A, const Matrix *C,
                            const Complex *poles, const Vector **eigenvectors,
                            Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    /* Spectral assignment:
     * For each eigenvalue lambda_i with desired eigenvector v_i:
     *   (A - L*C) * v_i = lambda_i * v_i
     * => A*v_i - L*C*v_i = lambda_i*v_i
     * => L*(C*v_i) = A*v_i - lambda_i*v_i
     *
     * For p=1: C*v_i is scalar, L = (A*v_i - lambda_i*v_i) / (C*v_i)
     * For p>1: Solve linear system for L's elements.
     */
    if (p == 1) {
        /* Simple SISO case: average over eigenvectors */
        matrix_fill(L, 0.0);
        int count = 0;
        for (int k = 0; k < n; k++) {
            const Vector *v = eigenvectors[k];
            if (!v || v->size != n) continue;

            Vector *Av = vector_create(n);
            matrix_vector_multiply(A, v, Av);

            double cv = 0.0;
            for (int i = 0; i < n; i++) cv += C->data[i] * v->data[i];

            if (fabs(cv) > 1e-12) {
                for (int i = 0; i < n; i++) {
                    double val = (Av->data[i] - poles[k].real * v->data[i]) / cv;
                    L->data[i] += val;
                }
                count++;
            }
            vector_free(Av);
        }
        if (count > 0) {
            for (int i = 0; i < n; i++) L->data[i] /= (double)count;
        }
        return 0;
    }

    /* MIMO: fall back to dyadic */
    return observer_gain_mimo_dyadic(A, C, poles, L);
}

/* =========================================================================
 * L5: MIMO Dyadic Reduction
 * ========================================================================= */

int observer_gain_mimo_dyadic(const Matrix *A, const Matrix *C,
                               const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    if (p == 1) {
        return observer_gain_dual_ackermann(A, C, poles, L);
    }

    /* Dyadic approach: L = L_w * w^T
     * Choose random w and design SISO observer for (A, w^T*C)
     * Repeat for p independent directions and sum.
     */
    matrix_fill(L, 0.0);

    /* Use p random directions */
    for (int dir = 0; dir < p; dir++) {
        /* Build direction vector w */
        Vector *w = vector_create(p);
        if (!w) continue;
        for (int i = 0; i < p; i++)
            w->data[i] = 0.3 + 0.1 * (double)((dir + i + 1) % 7);

        /* c_w = w^T * C (1 x n) */
        Matrix *Cw = matrix_create(1, n);
        if (!Cw) { vector_free(w); continue; }
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int i = 0; i < p; i++)
                sum += w->data[i] * C->data[i * C->cols + j];
            Cw->data[j] = sum;
        }

        /* Design SISO observer for (A, Cw) */
        Matrix *Lw = matrix_create(n, 1);
        if (observer_gain_dual_ackermann(A, Cw, poles, Lw) == 0) {
            /* Add contribution: L += Lw * w^T */
            for (int i = 0; i < n; i++)
                for (int j = 0; j < p; j++)
                    L->data[i * p + j] += Lw->data[i] * w->data[j] / (double)p;
        }

        matrix_free(Cw); matrix_free(Lw); vector_free(w);
    }
    return 0;
}

/* =========================================================================
 * L8: Robust MIMO Observer Gain
 * ========================================================================= */

int observer_gain_mimo_robust(const Matrix *A, const Matrix *C,
                               const Complex *poles, Matrix *L) {
    if (!A || !C || !poles || !L) return -1;
    int n = A->rows, p = C->rows;

    /* Start with dyadic design */
    if (observer_gain_mimo_dyadic(A, C, poles, L) != 0) return -1;

    /* Iteratively refine to minimize condition number */
    double best_kappa = observer_gain_condition_number(A, C, L);
    Matrix *L_best = matrix_create_copy(L);

    for (int iter = 0; iter < 15; iter++) {
        /* Perturb L randomly and check improvement */
        for (int i = 0; i < n * p; i++) {
            double orig = L->data[i];
            double perturb = orig * (1.0 + 0.01 * ((double)(rand() % 200 - 100) / 100.0));
            L->data[i] = perturb;

            /* Check stability */
            Matrix *A_LC = matrix_create(n, n);
            Matrix *LC = matrix_create(n, n);
            matrix_multiply(L, C, LC);
            matrix_subtract(A, LC, A_LC);

            int stable = eigen_is_hurwitz(A_LC, 1e-8);
            matrix_free(A_LC); matrix_free(LC);

            if (stable) {
                double kappa = observer_gain_condition_number(A, C, L);
                if (kappa < best_kappa) {
                    best_kappa = kappa;
                    matrix_free(L_best);
                    L_best = matrix_create_copy(L);
                } else {
                    L->data[i] = orig; /* Revert */
                }
            } else {
                L->data[i] = orig; /* Revert */
            }
        }
    }

    /* Restore best design */
    for (int i = 0; i < n * p; i++) L->data[i] = L_best->data[i];
    matrix_free(L_best);
    return 0;
}

/* =========================================================================
 * L5: Verification and Analysis
 * ========================================================================= */

int observer_gain_verify(const Matrix *A, const Matrix *C, const Matrix *L,
                          const Complex *desired_poles, double tol) {
    if (!A || !C || !L) return -1;
    int n = A->rows;

    Matrix *A_LC = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_LC);

    Matrix *A_LC_copy = matrix_create_copy(A_LC);
    EigenResult *er = eigen_compute(A_LC_copy);
    if (!er) {
        matrix_free(A_LC); matrix_free(LC); matrix_free(A_LC_copy);
        return -1;
    }

    int n_match = eigen_verify_poles(desired_poles, n, er, tol);

    matrix_free(A_LC); matrix_free(LC); matrix_free(A_LC_copy);
    eigen_result_free(er);
    return n_match;
}

double observer_gain_condition_number(const Matrix *A, const Matrix *C,
                                       const Matrix *L) {
    if (!A || !C || !L) return -1.0;
    int n = A->rows;

    Matrix *A_LC = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_LC);

    /* Estimate condition number via 1-norm */
    double kappa = matrix_cond_estimate(A_LC);

    matrix_free(A_LC); matrix_free(LC);
    return kappa;
}

int observer_gain_is_stabilizing(const Matrix *A, const Matrix *C,
                                  const Matrix *L, double tol) {
    if (!A || !C || !L) return -1;
    int n = A->rows;

    Matrix *A_LC = matrix_create(n, n);
    Matrix *LC = matrix_create(n, n);
    matrix_multiply(L, C, LC);
    matrix_subtract(A, LC, A_LC);

    int stable = eigen_is_hurwitz(A_LC, tol);

    matrix_free(A_LC); matrix_free(LC);
    return stable;
}

/* =========================================================================
 * L5: Dual Controllability
 * ========================================================================= */

int dual_controllability_matrix(const Matrix *A, const Matrix *C, Matrix *C_dual) {
    if (!A || !C || !C_dual) return -1;
    int n = A->rows, p = C->rows;

    /* C_dual = [C^T, A^T*C^T, (A^T)^2*C^T, ..., (A^T)^{n-1}*C^T] */
    /* Size: n x (n*p). For SISO (p=1): n x n. */

    Matrix *AT = matrix_create(n, n);
    matrix_transpose(A, AT);

    Matrix *CT = matrix_create(n, p);
    matrix_transpose(C, CT);

    /* First block: C^T */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            C_dual->data[i * C_dual->cols + j] = CT->data[i * p + j];

    Matrix *AkCT = matrix_create_copy(CT);
    Matrix *temp = matrix_create(n, p);

    for (int k = 1; k < n; k++) {
        /* AkCT = AT * AkCT */
        matrix_multiply(AT, AkCT, temp);
        memcpy(AkCT->data, temp->data, (size_t)(n * p) * sizeof(double));

        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
                C_dual->data[i * C_dual->cols + (k * p + j)] = AkCT->data[i * p + j];
    }

    matrix_free(AT); matrix_free(CT); matrix_free(AkCT); matrix_free(temp);
    return 0;
}

int is_dual_controllable(const Matrix *A, const Matrix *C, double tol) {
    return is_observable(A, C, tol);
}
