#include <blas_reference.h>
#include <stdlib.h>

extern void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static int fb_zheevr_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zheevr_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zheevr_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_zheevr_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zheevr_min_lwork(int n) {
    return (n <= 1) ? 1 : (2 * n);
}

static int fb_zheevr_min_lrwork(int n) {
    return (n <= 1) ? 1 : (24 * n);
}

static int fb_zheevr_min_liwork(int n) {
    return (n <= 1) ? 1 : (10 * n);
}

static int fb_zheevr_selected(char range, double eigenvalue, int index1, double vl, double vu, int il, int iu) {
    if (range == 'A' || range == 'a') {
        return 1;
    }
    if (range == 'V' || range == 'v') {
        return eigenvalue >= vl && eigenvalue <= vu;
    }
    return index1 >= il && index1 <= iu;
}

static void fb_zheevr_copy_matrix(double _Complex *dst, int ldd, const double _Complex *src, int lds, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            dst[row + (col * ldd)] = src[row + (col * lds)];
        }
    }
}

LAPACK_AUX FBR_EXPORT void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda,
                                   double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                                   double _Complex *z, int *ldz, int *isuppz, double _Complex *work, int *lwork,
                                   double *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int min_dim = (nn > 1) ? nn : 1;
    const int want_vectors = fb_zheevr_wants_vectors(*jobz);
    const int min_ldz = want_vectors ? min_dim : 1;
    const int min_lwork = fb_zheevr_min_lwork(nn);
    const int min_lrwork = fb_zheevr_min_lrwork(nn);
    const int min_liwork = fb_zheevr_min_liwork(nn);
    int full_lwork = min_lwork;
    int full_lrwork = min_lrwork;
    int full_liwork = min_liwork;
    int query_lwork = -1;
    int query_lrwork = -1;
    int query_liwork = -1;
    double _Complex work_query[1] = {0};
    double rwork_query[1] = {0};
    int iwork_query[1] = {0};
    double _Complex *full_a = NULL;
    double _Complex *full_work = NULL;
    double *full_w = NULL;
    double *full_rwork = NULL;
    int *full_iwork = NULL;
    int index;

    (void)abstol;
    *info = 0;
    *m = 0;

    if (!fb_zheevr_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zheevr_valid_range(*range)) {
        *info = -2;
        return;
    }
    if (!fb_zheevr_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*lda < min_dim) {
        *info = -6;
        return;
    }
    if ((*range == 'V' || *range == 'v') && nn > 0 && *vu <= *vl) {
        *info = -8;
        return;
    }
    if ((*range == 'I' || *range == 'i') && nn > 0) {
        if (*il < 1 || *il > nn) {
            *info = -9;
            return;
        }
        if (*iu < *il || *iu > nn) {
            *info = -10;
            return;
        }
    }
    if (*ldz < min_ldz) {
        *info = -15;
        return;
    }

    zheevd_(jobz, uplo, n, a, lda, w, work_query, &query_lwork, rwork_query, &query_lrwork, iwork_query, &query_liwork,
            info);
    if (*info == 0) {
        if ((__real__ work_query[0]) > (double)full_lwork) {
            full_lwork = (int)(__real__ work_query[0]);
        }
        if (rwork_query[0] > (double)full_lrwork) {
            full_lrwork = (int)rwork_query[0];
        }
        if (iwork_query[0] > full_liwork) {
            full_liwork = iwork_query[0];
        }
    }
    *info = 0;

    if (work != NULL) {
        work[0] = (double)full_lwork + (0.0 * _Complex_I);
    }
    if (rwork != NULL) {
        rwork[0] = (double)full_lrwork;
    }
    if (iwork != NULL) {
        iwork[0] = full_liwork;
    }
    if (*lwork == -1 || *lrwork == -1 || *liwork == -1) {
        return;
    }
    if (*lwork < full_lwork) {
        *info = -18;
        return;
    }
    if (*lrwork < full_lrwork) {
        *info = -20;
        return;
    }
    if (*liwork < full_liwork) {
        *info = -22;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (double _Complex *)malloc(sizeof(double _Complex) * (*lda) * nn);
    full_work = (double _Complex *)malloc(sizeof(double _Complex) * full_lwork);
    full_w = (double *)malloc(sizeof(double) * nn);
    full_rwork = (double *)malloc(sizeof(double) * full_lrwork);
    full_iwork = (int *)malloc(sizeof(int) * full_liwork);
    if (full_a == NULL || full_work == NULL || full_w == NULL || full_rwork == NULL || full_iwork == NULL) {
        free(full_a);
        free(full_work);
        free(full_w);
        free(full_rwork);
        free(full_iwork);
        *info = -100;
        return;
    }

    fb_zheevr_copy_matrix(full_a, *lda, a, *lda, nn);
    zheevd_(jobz, uplo, n, full_a, lda, full_w, full_work, &full_lwork, full_rwork, &full_lrwork, full_iwork,
            &full_liwork, info);
    if (*info == 0) {
        if (isuppz != NULL) {
            for (index = 0; index < 2 * nn; index++) {
                isuppz[index] = 0;
            }
        }
        for (index = 0; index < nn; index++) {
            if (fb_zheevr_selected(*range, full_w[index], index + 1, *vl, *vu, *il, *iu)) {
                w[*m] = full_w[index];
                if (want_vectors) {
                    int row;

                    for (row = 0; row < nn; row++) {
                        z[row + (*m * (*ldz))] = full_a[row + (index * (*lda))];
                    }
                    if (isuppz != NULL) {
                        isuppz[2 * (*m)] = 1;
                        isuppz[(2 * (*m)) + 1] = nn;
                    }
                }
                (*m)++;
            }
        }
    }

    free(full_a);
    free(full_work);
    free(full_w);
    free(full_rwork);
    free(full_iwork);
}
