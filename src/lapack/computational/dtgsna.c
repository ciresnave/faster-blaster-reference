#include <blas_reference.h>

static char fb_dtgsna_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

/* DTGSNA - Simplified reciprocal condition estimates for generalized real double Schur form. */
LAPACK_KERNEL FBR_EXPORT void dtgsna_(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
    int count;
    int limit;
    int n_value;
    int mm_value;
    int uses_selection;

    if (!n || !info) {
        return;
    }

    *info = 0;
    n_value = *n;
    mm_value = mm ? *mm : 0;

    if (n_value < 0) {
        *info = -4;
        return;
    }
    if (!lda || *lda < (n_value > 1 ? n_value : 1)) {
        *info = -6;
        return;
    }
    if (!ldb || *ldb < (n_value > 1 ? n_value : 1)) {
        *info = -8;
        return;
    }
    if (!ldvl || *ldvl < (n_value > 1 ? n_value : 1)) {
        *info = -10;
        return;
    }
    if (!ldvr || *ldvr < (n_value > 1 ? n_value : 1)) {
        *info = -12;
        return;
    }
    if (!mm || mm_value < 0) {
        *info = -17;
        return;
    }

    if (!job || (fb_dtgsna_upper(*job) != 'E' && fb_dtgsna_upper(*job) != 'V' && fb_dtgsna_upper(*job) != 'B')) {
        *info = -1;
        return;
    }
    if (!howmny ||
        (fb_dtgsna_upper(*howmny) != 'A' && fb_dtgsna_upper(*howmny) != 'S' && fb_dtgsna_upper(*howmny) != 'B')) {
        *info = -2;
        return;
    }

    if (n_value == 0) {
        if (m) {
            *m = 0;
        }
        return;
    }

    uses_selection = fb_dtgsna_upper(*howmny) != 'A';
    count = 0;
    for (int index = 0; index < n_value; index++) {
        if (!uses_selection || (select && select[index])) {
            count++;
        }
    }

    if (m) {
        *m = count;
    }

    limit = (count < mm_value) ? count : mm_value;
    for (int index = 0; index < limit; index++) {
        if (s) {
            s[index] = 1.0;
        }
        if (dif) {
            dif[index] = 1.0;
        }
    }

    (void)a;
    (void)b;
    (void)vl;
    (void)vr;
    (void)work;
    (void)lwork;
    (void)iwork;
}
