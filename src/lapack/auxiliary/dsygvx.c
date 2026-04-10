#include <blas_reference.h>

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

static int fb_dsygvx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_dsygvx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_dsygvx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_dsygvx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

LAPACK_AUX FBR_EXPORT void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a,
                                   int *lda, double *b, int *ldb, double *vl, double *vu, int *il, int *iu,
                                   double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *lwork,
                                   int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_dsygvx_wants_vectors(*jobz);
    const int range_all = *range == 'A' || *range == 'a';
    const int range_value = *range == 'V' || *range == 'v';
    const int range_index = *range == 'I' || *range == 'i';
    int selected_count = 0;
    int read_index;

    (void)abstol;
    (void)iwork;

    *info = 0;
    *m = 0;

    if (*itype < 1 || *itype > 3 || !fb_dsygvx_valid_jobz(*jobz) || !fb_dsygvx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!fb_dsygvx_valid_range(*range)) {
        *info = -9;
        return;
    }
    if (nn < 0) {
        *info = -5;
        return;
    }
    if (*lda < ((nn > 0) ? nn : 1)) {
        *info = -7;
        return;
    }
    if (*ldb < ((nn > 0) ? nn : 1)) {
        *info = -9;
        return;
    }
    if (*ldz < 1 || (want_vectors && *ldz < nn)) {
        *info = -18;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double)(nn * nn + (2 * nn) + 1);
        }
        return;
    }
    if (*lwork < (((nn > 0) ? (nn * nn) + (2 * nn) : 0))) {
        *info = -9;
        return;
    }
    if (range_value && nn > 0 && *vu <= *vl) {
        *info = -9;
        return;
    }
    if (range_index) {
        if (*il < 1 || *il > ((nn > 0) ? nn : 1)) {
            *info = -12;
            return;
        }
        if (*iu < *il || *iu > nn) {
            *info = -13;
            return;
        }
    }
    if (nn == 0) {
        return;
    }

    if (dsygv_ref(*itype, *jobz, *uplo, *n, a, *lda, b, *ldb, w, work, *lwork, info) != 0 || *info != 0) {
        return;
    }

    for (read_index = 0; read_index < nn; read_index++) {
        int keep = 0;

        if (range_all) {
            keep = 1;
        } else if (range_value) {
            keep = w[read_index] > *vl && w[read_index] <= *vu;
        } else if (range_index) {
            keep = read_index >= (*il - 1) && read_index <= (*iu - 1);
        }

        if (!keep) {
            continue;
        }

        w[selected_count] = w[read_index];
        if (want_vectors) {
            int row;

            for (row = 0; row < nn; row++) {
                z[row + (selected_count * (*ldz))] = a[row + (read_index * (*lda))];
            }
            ifail[selected_count] = 0;
        }
        selected_count++;
    }

    *m = selected_count;
}