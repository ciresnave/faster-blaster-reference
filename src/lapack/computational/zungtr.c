#include <stdint.h>

#include <blas_reference.h>

extern void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);
extern void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static int fb_zungtr_is_upper(char uplo) {
    return uplo == 'U' || uplo == 'u';
}

static int fb_zungtr_is_lower(char uplo) {
    return uplo == 'L' || uplo == 'l';
}

LAPACK_KERNEL FBR_EXPORT void zungtr_(char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *tau,
                                      double _Complex *work, int *lwork, int *info) {
    if (!uplo || !n || !lda || !lwork || !info) {
        return;
    }

    const int n_val = *n;
    const int lda_val = *lda;
    const int lwork_val = *lwork;
    const int min_work = (n_val > 1) ? (n_val - 1) : 1;
    const int upper = fb_zungtr_is_upper(*uplo);
    const int lower = fb_zungtr_is_lower(*uplo);
    int iinfo = 0;

    *info = 0;
    if (!upper && !lower) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (lwork_val != -1 && lwork_val < min_work) {
        *info = -7;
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

    int all_tau_zero = 1;
    for (int i = 0; i < n_val - 1; ++i) {
        if (tau[i] != (0.0 + (0.0 * _Complex_I))) {
            all_tau_zero = 0;
            break;
        }
    }
    if (all_tau_zero) {
        for (int col = 0; col < n_val; ++col) {
            for (int row = 0; row < n_val; ++row) {
                a[row + (col * lda_val)] = (row == col) ? (1.0 + (0.0 * _Complex_I)) : (0.0 + (0.0 * _Complex_I));
            }
        }
        return;
    }

    if (upper) {
        for (int j = 0; j < n_val - 1; ++j) {
            for (int i = 0; i < j; ++i) {
                a[i + (j * lda_val)] = a[i + ((j + 1) * lda_val)];
            }
            a[(n_val - 1) + (j * lda_val)] = 0.0 + (0.0 * _Complex_I);
        }
        for (int i = 0; i < n_val - 1; ++i) {
            a[i + ((n_val - 1) * lda_val)] = 0.0 + (0.0 * _Complex_I);
        }
        a[(n_val - 1) + ((n_val - 1) * lda_val)] = 1.0 + (0.0 * _Complex_I);

        if (n_val > 1) {
            int nn = n_val - 1;
            zungql_(&nn, &nn, &nn, a, lda, tau, work, lwork, &iinfo);
        }
    } else {
        for (int j = n_val - 1; j >= 1; --j) {
            a[j * lda_val] = 0.0 + (0.0 * _Complex_I);
            for (int i = j + 1; i < n_val; ++i) {
                a[i + (j * lda_val)] = a[i + ((j - 1) * lda_val)];
            }
        }
        a[0] = 1.0 + (0.0 * _Complex_I);
        for (int i = 1; i < n_val; ++i) {
            a[i] = 0.0 + (0.0 * _Complex_I);
            a[0 + (i * lda_val)] = 0.0 + (0.0 * _Complex_I);
        }

        if (n_val > 1) {
            int nn = n_val - 1;
            zungqr_(&nn, &nn, &nn, &a[1 + lda_val], lda, tau, work, lwork, &iinfo);
        }
    }

    *info = iinfo;
}
