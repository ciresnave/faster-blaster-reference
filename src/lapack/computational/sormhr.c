#include <blas_reference.h>
/**
 * SORMHR - Multiply by orthogonal matrix from SGEHRD (Hessenberg reduction)
 *
 * Applies the orthogonal matrix Q (or Q**T) from the Hessenberg reduction
 * SGEHRD to a general matrix C:
 *   C := Q*C  or  C := Q**T*C
 *
 * Algorithm: Apply stored Householder reflectors using SORMQR.
 */

#include <stdlib.h>

static void fb_build_sormhr_q(int n, int ilo, int ihi, const float *a, int lda, const float *tau, float *q) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            q[row + col * n] = (row == col) ? 1.0f : 0.0f;
        }
    }

    const int first = ilo - 1;
    const int last = ihi - 2;
    for (int k = last; k >= first; --k) {
        const int start = k + 1;
        if (start >= ihi) {
            continue;
        }

        for (int col = 0; col < n; ++col) {
            float dot = q[start + col * n];
            for (int row = start + 1; row < ihi; ++row) {
                dot += a[row + k * lda] * q[row + col * n];
            }
            dot *= tau[k - first];
            q[start + col * n] -= dot;
            for (int row = start + 1; row < ihi; ++row) {
                q[row + col * n] -= a[row + k * lda] * dot;
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda,
                                      float *tau, float *c, int *ldc, float *work, int *lwork, int *info) {
    if (!side || !trans || !m || !n || !ilo || !ihi || !lda || !ldc || !lwork || !info) {
        return;
    }

    const int left = (side[0] == 'L' || side[0] == 'l');
    const int right = (side[0] == 'R' || side[0] == 'r');
    const int notran = (trans[0] == 'N' || trans[0] == 'n');
    const int transpose = (trans[0] == 'T' || trans[0] == 't');
    const int mm = *m;
    const int nn = *n;
    const int ilov = *ilo;
    const int ihiv = *ihi;
    const int ldav = *lda;
    const int ldcv = *ldc;
    const int lworkv = *lwork;
    const int nq = left ? mm : nn;
    const int min_work = left ? ((nn > 0) ? nn : 1) : ((mm > 0) ? mm : 1);

    *info = 0;
    if (!left && !right) {
        *info = -1;
        return;
    }
    if (!notran && !transpose) {
        *info = -2;
        return;
    }
    if (mm < 0) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (ilov < 1 || ilov > ((nq > 0) ? nq : 1)) {
        *info = -5;
        return;
    }
    if (ihiv < ((ilov > 1) ? (ilov - 1) : 0) || ihiv > nq) {
        *info = -6;
        return;
    }
    if (ldav < ((nq > 0) ? nq : 1)) {
        *info = -8;
        return;
    }
    if (ldcv < ((mm > 0) ? mm : 1)) {
        *info = -11;
        return;
    }
    if (lworkv != -1 && lworkv < min_work) {
        *info = -13;
        return;
    }

    if (work) {
        work[0] = (float)min_work;
    }
    if (lworkv == -1 || mm == 0 || nn == 0) {
        return;
    }
    if (!a || !tau || !c) {
        return;
    }

    float *q = (float *)malloc((size_t)nq * (size_t)nq * sizeof(float));
    float *result = (float *)malloc((size_t)mm * (size_t)nn * sizeof(float));
    if (!q || !result) {
        free(q);
        free(result);
        return;
    }

    fb_build_sormhr_q(nq, ilov, ihiv, a, ldav, tau, q);
    if (left) {
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < mm; ++row) {
                float sum = 0.0f;
                for (int inner = 0; inner < mm; ++inner) {
                    const float qval = notran ? q[row + inner * nq] : q[inner + row * nq];
                    sum += qval * c[inner + col * ldcv];
                }
                result[row + col * mm] = sum;
            }
        }
    } else {
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < mm; ++row) {
                float sum = 0.0f;
                for (int inner = 0; inner < nn; ++inner) {
                    const float qval = notran ? q[inner + col * nq] : q[col + inner * nq];
                    sum += c[row + inner * ldcv] * qval;
                }
                result[row + col * mm] = sum;
            }
        }
    }

    for (int col = 0; col < nn; ++col) {
        for (int row = 0; row < mm; ++row) {
            c[row + col * ldcv] = result[row + col * mm];
        }
    }

    free(q);
    free(result);
}
