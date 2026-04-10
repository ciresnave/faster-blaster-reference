/* sorgtr - Generate orthogonal matrix from symmetric tridiagonal reduction. */
#include <stdint.h>

#include <blas_reference.h>

extern void sorgql_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
                    const int *lwork, int *info);
extern void sorgqr_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
                    const int *lwork, int *info);

static int fb_sorgtr_is_upper(char uplo) {
    return uplo == 'U' || uplo == 'u';
}

static int fb_sorgtr_is_lower(char uplo) {
    return uplo == 'L' || uplo == 'l';
}

LAPACK_KERNEL FBR_EXPORT void sorgtr_(char *uplo, int *n, float *a, int *lda, const float *tau, float *work, int *lwork,
                                      int *info) {
    if (!uplo || !n || !lda || !lwork || !info) {
        return;
    }

    const int n_val = *n;
    const int lda_val = *lda;
    const int lwork_val = *lwork;
    const int min_work = (n_val > 1) ? (n_val - 1) : 1;
    const int upper = fb_sorgtr_is_upper(*uplo);
    const int lower = fb_sorgtr_is_lower(*uplo);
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
        work[0] = (float)min_work;
    }
    if (lwork_val == -1 || n_val == 0) {
        return;
    }
    if (!a || !tau) {
        return;
    }

    if (upper) {
        for (int j = 0; j < n_val - 1; ++j) {
            for (int i = 0; i < j; ++i) {
                a[i + (j * lda_val)] = a[i + ((j + 1) * lda_val)];
            }
            a[(n_val - 1) + (j * lda_val)] = 0.0F;
        }
        for (int i = 0; i < n_val - 1; ++i) {
            a[i + ((n_val - 1) * lda_val)] = 0.0F;
        }
        a[(n_val - 1) + ((n_val - 1) * lda_val)] = 1.0F;

        if (n_val > 1) {
            const int nn = n_val - 1;
            sorgql_(&nn, &nn, &nn, a, lda, tau, work, lwork, &iinfo);
        }
    } else {
        for (int j = n_val - 1; j >= 1; --j) {
            a[j * lda_val] = 0.0F;
            for (int i = j + 1; i < n_val; ++i) {
                a[i + (j * lda_val)] = a[i + ((j - 1) * lda_val)];
            }
        }
        a[0] = 1.0F;
        for (int i = 1; i < n_val; ++i) {
            a[i] = 0.0F;
            a[0 + (i * lda_val)] = 0.0F;
        }

        if (n_val > 1) {
            const int nn = n_val - 1;
            int tau_all_zero = 1;
            for (int i = 0; i < nn; ++i) {
                if (tau[i] != 0.0F) {
                    tau_all_zero = 0;
                    break;
                }
            }

            if (tau_all_zero) {
                for (int j = 1; j < n_val; ++j) {
                    for (int i = 1; i < n_val; ++i) {
                        a[i + (j * lda_val)] = (i == j) ? 1.0F : 0.0F;
                    }
                }
            } else {
                sorgqr_(&nn, &nn, &nn, &a[1 + lda_val], lda, tau, work, lwork, &iinfo);
            }
        }
    }

    *info = iinfo;
}
