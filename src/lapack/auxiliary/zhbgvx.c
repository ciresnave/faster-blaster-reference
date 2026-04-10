#include <blas_reference.h>

extern void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                   double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                   double *rwork, int *info);

static int fb_zhbgvx_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zhbgvx_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zhbgvx_valid_range(char range) {
    return range == 'A' || range == 'a' || range == 'V' || range == 'v' || range == 'I' || range == 'i';
}

static int fb_zhbgvx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zhbgvx_select_by_value(double value, double vl, double vu) {
    return value > vl && value <= vu;
}

LAPACK_AUX FBR_EXPORT void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab,
                                   int *ldab, double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl,
                                   double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                                   int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zhbgvx_wants_vectors(*jobz);
    const int range_all = *range == 'A' || *range == 'a';
    const int range_value = *range == 'V' || *range == 'v';
    const int range_index = *range == 'I' || *range == 'i';
    int selected_count = 0;
    int read_index;

    (void)q;
    (void)abstol;
    (void)iwork;

    *info = 0;
    *m = 0;

    if (!fb_zhbgvx_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zhbgvx_valid_range(*range)) {
        *info = -2;
        return;
    }
    if (!fb_zhbgvx_valid_uplo(*uplo)) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (*ka < 0) {
        *info = -5;
        return;
    }
    if (*kb < 0 || *kb > *ka) {
        *info = -6;
        return;
    }
    if (*ldab < (*ka + 1)) {
        *info = -8;
        return;
    }
    if (*ldbb < (*kb + 1)) {
        *info = -10;
        return;
    }
    if (*ldq < 1 || (want_vectors && *ldq < nn)) {
        *info = -12;
        return;
    }
    if (range_value && nn > 0 && *vu <= *vl) {
        *info = -14;
        return;
    }
    if (range_index) {
        if (*il < 1 || *il > ((nn > 0) ? nn : 1)) {
            *info = -15;
            return;
        }
        if (*iu < ((*il < nn) ? *il : nn) || *iu > nn) {
            *info = -16;
            return;
        }
    }
    if (*ldz < 1 || (want_vectors && *ldz < nn)) {
        *info = -21;
        return;
    }
    if (nn == 0) {
        return;
    }

    zhbgv_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, rwork, info);
    if (*info != 0) {
        return;
    }

    for (read_index = 0; read_index < nn; read_index++) {
        int keep = 0;

        if (range_all) {
            keep = 1;
        } else if (range_value) {
            keep = fb_zhbgvx_select_by_value(w[read_index], *vl, *vu);
        } else if (range_index) {
            keep = read_index >= (*il - 1) && read_index <= (*iu - 1);
        }

        if (keep) {
            if (selected_count != read_index) {
                w[selected_count] = w[read_index];
                if (want_vectors) {
                    int row;

                    for (row = 0; row < nn; row++) {
                        z[row + (selected_count * (*ldz))] = z[row + (read_index * (*ldz))];
                    }
                }
            }
            if (want_vectors) {
                ifail[selected_count] = 0;
            }
            selected_count++;
        }
    }

    *m = selected_count;
}
