/* SORGHR - Generate the orthogonal matrix from Hessenberg reflectors. */
#include <blas_reference.h>

#include <stdlib.h>

static void fb_build_sorghr_q(int n, int ilo, int ihi, const float *a, int lda, const float *tau, float *q) {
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

LAPACK_KERNEL FBR_EXPORT void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work,
                                      int *lwork, int *info) {
    if (!n || !ilo || !ihi || !lda || !lwork || !info) {
        return;
    }

    const int n_val = *n;
    const int ilo_val = *ilo;
    const int ihi_val = *ihi;
    const int lda_val = *lda;
    const int lwork_val = *lwork;
    const int min_work = (n_val > 0) ? n_val : 1;

    *info = 0;
    if (n_val < 0) {
        *info = -1;
        return;
    }
    if (ilo_val < 1 || ilo_val > ((n_val > 0) ? n_val : 1)) {
        *info = -2;
        return;
    }
    if (ihi_val < ((ilo_val > 1) ? (ilo_val - 1) : 0) || ihi_val > n_val) {
        *info = -3;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (lwork_val != -1 && lwork_val < min_work) {
        *info = -8;
        return;
    }

    if (work) {
        work[0] = (float)min_work;
    }
    if (lwork_val == -1 || n_val == 0) {
        return;
    }
    if (!a || !tau) {
        return;
    }

    float *q = (float *)malloc((size_t)n_val * (size_t)n_val * sizeof(float));
    if (!q) {
        return;
    }

    fb_build_sorghr_q(n_val, ilo_val, ihi_val, a, lda_val, tau, q);
    for (int col = 0; col < n_val; ++col) {
        for (int row = 0; row < n_val; ++row) {
            a[row + col * lda_val] = q[row + col * n_val];
        }
    }

    free(q);
}
