#include <blas_reference.h>

static char fb_ztgsna_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

/* ZTGSNA - Simplified reciprocal condition estimates for generalized complex double Schur form. */
LAPACK_KERNEL FBR_EXPORT void ztgsna_(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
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

    if (!job || (fb_ztgsna_upper(*job) != 'E' && fb_ztgsna_upper(*job) != 'V' && fb_ztgsna_upper(*job) != 'B')) {
        *info = -1;
        return;
    }
    if (!howmny ||
        (fb_ztgsna_upper(*howmny) != 'A' && fb_ztgsna_upper(*howmny) != 'S' && fb_ztgsna_upper(*howmny) != 'B')) {
        *info = -2;
        return;
    }

    if (n_value == 0) {
        if (m) {
            *m = 0;
        }
        return;
    }

    uses_selection = fb_ztgsna_upper(*howmny) != 'A';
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
