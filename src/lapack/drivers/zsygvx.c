#include <stdint.h>

#include <blas_reference.h>
#include <stdlib.h>

extern void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);

static int fb_zsygvx_matches_range(char range, int index, double eigenvalue, double vl, double vu, int il, int iu) {
    if (range == 'A' || range == 'a') {
        return 1;
    }
    if (range == 'V' || range == 'v') {
        return eigenvalue > vl && eigenvalue <= vu;
    }
    return index >= il && index <= iu;
}

LAPACK_AUX FBR_EXPORT void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                                   double _Complex *a, int *lda, double _Complex *b, int *ldb, double *vl, double *vu,
                                   int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz,
                                   double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail,
                                   int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int required_lwork = (nn > 1) ? (2 * nn * nn + (2 * nn)) : 2;
    const int required_rwork = (nn > 1) ? (2 * nn) : 1;
    double _Complex *a_copy = NULL;
    double _Complex *b_copy = NULL;
    double _Complex *solve_work = NULL;
    double *solve_rwork = NULL;
    double *all_w = NULL;
    int solve_lwork = 0;
    int selected = 0;
    char solve_jobz = 'N';

    (void)abstol;
    (void)iwork;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (lwork != NULL && *lwork == -1) {
        if (work != NULL) {
            work[0] = (double _Complex)required_lwork;
        }
        if (rwork != NULL) {
            rwork[0] = (double)required_rwork;
        }
        return;
    }

    if (range == NULL || !((range[0] == 'A') || (range[0] == 'a') || (range[0] == 'V') || (range[0] == 'v') ||
                           (range[0] == 'I') || (range[0] == 'i'))) {
        *info = -3;
        return;
    }
    if (m == NULL) {
        *info = -15;
        return;
    }
    *m = 0;
    if (w == NULL) {
        *info = -16;
        return;
    }
    if ((jobz != NULL) && (jobz[0] == 'V' || jobz[0] == 'v')) {
        if (z == NULL) {
            *info = -17;
            return;
        }
        if (ldz == NULL || *ldz < ((nn > 0) ? nn : 1)) {
            *info = -18;
            return;
        }
        solve_jobz = 'V';
    }
    if (work == NULL) {
        *info = -19;
        return;
    }
    if (lwork == NULL || *lwork < required_lwork) {
        *info = -20;
        return;
    }
    if (rwork == NULL) {
        *info = -21;
        return;
    }
    if (ifail == NULL) {
        *info = -23;
        return;
    }
    if ((range[0] == 'I' || range[0] == 'i') && (il == NULL || iu == NULL || *il < 1 || *iu < *il || *iu > nn)) {
        *info = -12;
        return;
    }
    if ((range[0] == 'V' || range[0] == 'v') && (vl == NULL || vu == NULL || *vu <= *vl)) {
        *info = -10;
        return;
    }
    if (nn == 0) {
        return;
    }

    a_copy = (double _Complex *)calloc((size_t)(*lda) * (size_t)nn, sizeof(double _Complex));
    b_copy = (double _Complex *)calloc((size_t)(*ldb) * (size_t)nn, sizeof(double _Complex));
    solve_work = (double _Complex *)calloc((size_t)required_lwork, sizeof(double _Complex));
    solve_rwork = (double *)calloc((size_t)required_rwork, sizeof(double));
    all_w = (double *)calloc((size_t)nn, sizeof(double));
    if (a_copy == NULL || b_copy == NULL || solve_work == NULL || solve_rwork == NULL || all_w == NULL) {
        free(a_copy);
        free(b_copy);
        free(solve_work);
        free(solve_rwork);
        free(all_w);
        *info = -19;
        return;
    }

    for (int col = 0; col < nn; ++col) {
        for (int row = 0; row < *lda; ++row) {
            a_copy[row + (col * (*lda))] = a[row + (col * (*lda))];
        }
        for (int row = 0; row < *ldb; ++row) {
            b_copy[row + (col * (*ldb))] = b[row + (col * (*ldb))];
        }
    }

    solve_lwork = required_lwork;
    zsygv_(itype, &solve_jobz, uplo, n, a_copy, lda, b_copy, ldb, all_w, solve_work, &solve_lwork, solve_rwork, info);
    if (*info == 0) {
        for (int index = 1; index <= nn; ++index) {
            const double lower = (vl != NULL) ? *vl : 0.0;
            const double upper = (vu != NULL) ? *vu : 0.0;
            const int lower_index = (il != NULL) ? *il : 1;
            const int upper_index = (iu != NULL) ? *iu : nn;

            if (fb_zsygvx_matches_range(range[0], index, all_w[index - 1], lower, upper, lower_index, upper_index)) {
                w[selected] = all_w[index - 1];
                ifail[selected] = 0;
                if (solve_jobz == 'V') {
                    for (int row = 0; row < nn; ++row) {
                        z[row + (selected * (*ldz))] = a_copy[row + ((index - 1) * (*lda))];
                    }
                }
                selected++;
            }
        }
        *m = selected;
    }

    free(a_copy);
    free(b_copy);
    free(solve_work);
    free(solve_rwork);
    free(all_w);
}

