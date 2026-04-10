#include <blas_reference.h>

#include <stdlib.h>

/* ZUNGHR - Generate the unitary matrix from Hessenberg reflectors. */
static void fb_build_zunghr_q(int n, int ilo, int ihi, const double _Complex *a, int lda, const double _Complex *tau,
                              double _Complex *q) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            q[row + col * n] = (row == col) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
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
            double _Complex dot = q[start + col * n];
            for (int row = start + 1; row < ihi; ++row) {
                dot += conj(a[row + k * lda]) * q[row + col * n];
            }
            dot *= tau[k - first];
            q[start + col * n] -= dot;
            for (int row = start + 1; row < ihi; ++row) {
                q[row + col * n] -= a[row + k * lda] * dot;
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                                      const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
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
        work[0] = (double)min_work + (0.0 * _Complex_I);
    }
    if (lwork_val == -1 || n_val == 0) {
        return;
    }
    if (!a || !tau) {
        return;
    }

    double _Complex *q = (double _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(double _Complex));
    if (!q) {
        return;
    }

    fb_build_zunghr_q(n_val, ilo_val, ihi_val, a, lda_val, tau, q);
    for (int col = 0; col < n_val; ++col) {
        for (int row = 0; row < n_val; ++row) {
            a[row + col * lda_val] = q[row + col * n_val];
        }
    }

    free(q);
}
