#include <stdint.h>

#include <blas_reference.h>
#include <stdlib.h>

extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

static int fb_csygvx_matches_range(char range, int index, float eigenvalue, float vl, float vu, int il, int iu) {
    if (range == 'A' || range == 'a') {
        return 1;
    }
    if (range == 'V' || range == 'v') {
        return eigenvalue > vl && eigenvalue <= vu;
    }
    return index >= il && index <= iu;
}

LAPACK_AUX FBR_EXPORT void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                                   float _Complex *a, int *lda, float _Complex *b, int *ldb, float *vl, float *vu,
                                   int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz,
                                   float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int required_lwork = (nn > 1) ? (2 * nn * nn + (2 * nn)) : 2;
    const int required_rwork = (nn > 1) ? (2 * nn) : 1;
    float _Complex *a_copy = NULL;
    float _Complex *b_copy = NULL;
    float _Complex *solve_work = NULL;
    float *solve_rwork = NULL;
    float *all_w = NULL;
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
            work[0] = (float _Complex)required_lwork;
        }
        if (rwork != NULL) {
            rwork[0] = (float)required_rwork;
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

    a_copy = (float _Complex *)calloc((size_t)(*lda) * (size_t)nn, sizeof(float _Complex));
    b_copy = (float _Complex *)calloc((size_t)(*ldb) * (size_t)nn, sizeof(float _Complex));
    solve_work = (float _Complex *)calloc((size_t)required_lwork, sizeof(float _Complex));
    solve_rwork = (float *)calloc((size_t)required_rwork, sizeof(float));
    all_w = (float *)calloc((size_t)nn, sizeof(float));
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
    csygv_(itype, &solve_jobz, uplo, n, a_copy, lda, b_copy, ldb, all_w, solve_work, &solve_lwork, solve_rwork, info);
    if (*info == 0) {
        for (int index = 1; index <= nn; ++index) {
            const float lower = (vl != NULL) ? *vl : 0.0F;
            const float upper = (vu != NULL) ? *vu : 0.0F;
            const int lower_index = (il != NULL) ? *il : 1;
            const int upper_index = (iu != NULL) ? *iu : nn;

            if (fb_csygvx_matches_range(range[0], index, all_w[index - 1], lower, upper, lower_index, upper_index)) {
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

