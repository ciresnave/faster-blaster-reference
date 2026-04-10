#include <blas_reference.h>

/* CUNMHR - Apply the unitary matrix from a Hessenberg reduction. */
#include <stdlib.h>

static void fb_build_cunmhr_q(int n, int ilo, int ihi, const float _Complex *a, int lda, const float _Complex *tau,
                              float _Complex *q) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            q[row + col * n] = (row == col) ? (1.0f + 0.0f * _Complex_I) : (0.0f + 0.0f * _Complex_I);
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
            float _Complex dot = q[start + col * n];
            for (int row = start + 1; row < ihi; ++row) {
                dot += conjf(a[row + k * lda]) * q[row + col * n];
            }
            dot *= tau[k - first];
            q[start + col * n] -= dot;
            for (int row = start + 1; row < ihi; ++row) {
                q[row + col * n] -= a[row + k * lda] * dot;
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a,
                                      int *lda, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work,
                                      int *lwork, int *info) {
    if (!side || !trans || !m || !n || !ilo || !ihi || !lda || !ldc || !lwork || !info) {
        return;
    }

    const int left = (side[0] == 'L' || side[0] == 'l');
    const int right = (side[0] == 'R' || side[0] == 'r');
    const int notran = (trans[0] == 'N' || trans[0] == 'n');
    const int conj_trans = (trans[0] == 'C' || trans[0] == 'c' || trans[0] == 'T' || trans[0] == 't');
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
    if (!notran && !conj_trans) {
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
        work[0] = (float)min_work + (0.0f * _Complex_I);
    }
    if (lworkv == -1 || mm == 0 || nn == 0) {
        return;
    }
    if (!a || !tau || !c) {
        return;
    }

    float _Complex *q = (float _Complex *)malloc((size_t)nq * (size_t)nq * sizeof(float _Complex));
    float _Complex *result = (float _Complex *)malloc((size_t)mm * (size_t)nn * sizeof(float _Complex));
    if (!q || !result) {
        free(q);
        free(result);
        return;
    }

    fb_build_cunmhr_q(nq, ilov, ihiv, a, ldav, tau, q);
    if (left) {
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < mm; ++row) {
                float _Complex sum = 0.0f + 0.0f * _Complex_I;
                for (int inner = 0; inner < mm; ++inner) {
                    const float _Complex qval = notran ? q[row + inner * nq] : conjf(q[inner + row * nq]);
                    sum += qval * c[inner + col * ldcv];
                }
                result[row + col * mm] = sum;
            }
        }
    } else {
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < mm; ++row) {
                float _Complex sum = 0.0f + 0.0f * _Complex_I;
                for (int inner = 0; inner < nn; ++inner) {
                    const float _Complex qval = notran ? q[inner + col * nq] : conjf(q[col + inner * nq]);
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
