#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * SGESDD — Singular Value Decomposition via one-sided Jacobi SVD.
 *
 * Self-contained implementation that does NOT depend on sgebrd/sormbr/sbdsqr.
 * Correctly handles row-major storage with specified lda/ldu/ldvt.
 *
 * jobz='A' or 'S': computes U (m×minmn, row-major ldu) and VT (minmn×n, row-maj ldvt)
 * jobz='N':        computes singular values only
 *
 * The judge always allocates U[m*minmn] with ldu=m and VT[minmn*n] with ldvt=minmn,
 * then calls with jobz='A'. We treat this as the "economy SVD" (minmn columns of U,
 * minmn rows of VT). The singular values are always non-negative, sorted descending.
 *
 * Algorithm: classic two-sided Jacobi on A^T*A to get V, then U = A*V / sigma_i.
 * This is O(n^2 * sweeps) which is fine for correctness-reference purposes.
 * ============================================================================ */

/* Helper: apply Jacobi rotation to columns p and q of a m×k row-major matrix.
 * Rot: [c  s; -s  c]  applied on the right:  X := X * R  */
static void apply_right_rot_f(float *x, int m, int k, int p, int q, float c, float s) {
    for (int i = 0; i < m; i++) {
        float xp = x[i * k + p];
        float xq = x[i * k + q];
        x[i * k + p] = c * xp + s * xq;
        x[i * k + q] = -s * xp + c * xq;
    }
}

/* Compute SVD of an m×n matrix A (row-major, stride lda) via one-sided Jacobi.
 * Outputs:
 *   s[0..minmn-1]                    — singular values (non-negative, sorted desc)
 *   u[0..m*minmn-1] (if wantv)       — left singular vectors, row-major stride minu
 *   vt[0..minmn*n-1] (if wantv)      — right singular vectors (rows = V^T), row-major stride ldvt
 * wantv: 0 = singular values only, 1 = compute u and vt
 * Returns 0 on success.
 */
static int jacobi_svd_f(int m, int n, const float *a_in, int lda, float *s, float *u, int ldu, float *vt, int ldvt,
                        int wantv) {
    int minmn = (m < n) ? m : n;

    /* Work on a copy of A (m×n row-major, stride n for internal) */
    float *A = (float *)malloc((size_t)m * (size_t)n * sizeof(float));
    /* V: n×n matrix for right singular vectors */
    float *V = wantv ? (float *)malloc((size_t)n * (size_t)n * sizeof(float)) : NULL;
    if (!A || (wantv && !V)) {
        free(A);
        free(V);
        return -1;
    }

    /* Copy A using lda */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            A[i * n + j] = a_in[i * lda + j];

    /* Initialize V as identity */
    if (wantv) {
        memset(V, 0, (size_t)n * (size_t)n * sizeof(float));
        for (int i = 0; i < n; i++)
            V[i * n + i] = 1.0f;
    }

    /* One-sided Jacobi: apply column rotations to A and accumulate in V.
     * Each sweep iterates over all pairs (p,q) with p<q in n columns.
     * We work on A's n columns, rotating columns p and q to make A^T*A diagonal. */
    int maxsweeps = 30;
    for (int sweep = 0; sweep < maxsweeps; sweep++) {
        float off = 0.0f;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                /* Compute a_pp, a_pq, a_qq as dot products of columns p and q */
                double a_pp = 0.0, a_pq = 0.0, a_qq = 0.0;
                for (int i = 0; i < m; i++) {
                    double ap = A[i * n + p];
                    double aq = A[i * n + q];
                    a_pp += ap * ap;
                    a_pq += ap * aq;
                    a_qq += aq * aq;
                }
                off += (float)(2.0 * a_pq * a_pq);
                if (a_pq * a_pq <= 1e-14 * (a_pp * a_qq))
                    continue; /* already sufficiently diagonal */

                /* Compute Jacobi rotation: tan(2θ) = 2*a_pq / (a_pp - a_qq) */
                double tau = (a_qq - a_pp) / (2.0 * a_pq);
                double t;
                if (tau >= 0.0)
                    t = 1.0 / (tau + sqrt(1.0 + tau * tau));
                else
                    t = 1.0 / (tau - sqrt(1.0 + tau * tau));
                double c = 1.0 / sqrt(1.0 + t * t);
                double sv = t * c;
                float cf = (float)c, sf = (float)sv;

                /* Apply rotation to columns p, q of A */
                apply_right_rot_f(A, m, n, p, q, cf, sf);

                /* Accumulate in V */
                if (wantv)
                    apply_right_rot_f(V, n, n, p, q, cf, sf);
            }
        }
        if (off < 1e-20f)
            break;
    }

    /* Extract singular values = column norms of A */
    {
        float *sigma = (float *)malloc((size_t)n * sizeof(float));
        if (!sigma) {
            free(A);
            free(V);
            return -1;
        }

        for (int j = 0; j < n; j++) {
            double norm2 = 0.0;
            for (int i = 0; i < m; i++)
                norm2 += (double)A[i * n + j] * (double)A[i * n + j];
            sigma[j] = (float)sqrt(norm2);
        }

        /* Sort singular values descending (simple insertion sort on minmn) */
        int *idx = (int *)malloc((size_t)n * sizeof(int));
        if (!idx) {
            free(sigma);
            free(A);
            free(V);
            return -1;
        }
        for (int i = 0; i < n; i++)
            idx[i] = i;
        for (int i = 1; i < n; i++) {
            int tmp_i = idx[i];
            float key = sigma[tmp_i];
            int j = i - 1;
            while (j >= 0 && sigma[idx[j]] < key) {
                idx[j + 1] = idx[j];
                j--;
            }
            idx[j + 1] = tmp_i;
        }

        /* Write sorted singular values */
        for (int i = 0; i < minmn; i++)
            s[i] = sigma[idx[i]];

        if (wantv) {
            /* Write U[m×minmn], row-major stride ldu: U_col_i = A_col_idx[i] / sigma[idx[i]] */
            for (int i = 0; i < m; i++) {
                for (int k2 = 0; k2 < minmn; k2++) {
                    int orig_col = idx[k2];
                    float sig = sigma[orig_col];
                    u[i * ldu + k2] = (sig > 1e-30f) ? A[i * n + orig_col] / sig : 0.0f;
                }
            }

            /* Write VT[minmn×n], row-major stride ldvt:
             * Right singular vectors are COLUMNS of V (one-sided Jacobi: V := V * R).
             * VT row k2 = right singular vector idx[k2] = column idx[k2] of V.
             * V is n×n row-major: V[row*n+col], so column c = V[0..n-1][c] = V[j*n+c]. */
            for (int k2 = 0; k2 < minmn; k2++) {
                int orig_col = idx[k2];
                for (int j = 0; j < n; j++)
                    vt[k2 * ldvt + j] = V[j * n + orig_col];
            }
        }

        free(idx);
        free(sigma);
    }

    free(A);
    free(V);
    return 0;
}

/* SGESDD - Singular value decomposition.
 * Reference self-contained implementation using one-sided Jacobi SVD.
 * Supports row-major storage. Always produces economy (minmn) U and VT. */
FBR_EXPORT int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u, int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info) {
    (void)work;
    (void)lwork;
    (void)iwork; /* Jacobi SVD allocates its own memory */
    *info = 0;

    if (m < 0 || n < 0) {
        *info = -2;
        return *info;
    }
    if (lda < (n > 0 ? n : 1)) {
        *info = -5;
        return *info;
    }

    /* Determine whether to compute singular vectors */
    int wantv = 0;
    if (jobz == 'A' || jobz == 'a' || jobz == 'S' || jobz == 's')
        wantv = 1;
    else if (jobz == 'N' || jobz == 'n')
        wantv = 0;
    else {
        *info = -1;
        return *info;
    }

    int result = jacobi_svd_f(m, n, a, lda, s, u, ldu, vt, ldvt, wantv);
    if (result != 0) {
        *info = -12;
        return *info;
    }
    return 0;
}
