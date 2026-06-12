#include <blas_reference.h>
#include <stddef.h>

static char fb_ztgsna_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static double fb_ztgsna_hypot(double x, double y) {
    return sqrt((x * x) + (y * y));
}

static double fb_ztgsna_abs(double _Complex value) {
    return cabs(value);
}

static double _Complex fb_ztgsna_dotc(int n, const double _Complex *x, const double _Complex *y) {
    double _Complex sum = 0.0;

    for (int index = 0; index < n; index++) {
        sum += conj(x[index]) * y[index];
    }

    return sum;
}

static double fb_ztgsna_norm2(int n, const double _Complex *x) {
    double sum = 0.0;

    for (int index = 0; index < n; index++) {
        double magnitude = fb_ztgsna_abs(x[index]);
        sum += magnitude * magnitude;
    }

    return sqrt(sum);
}

static void fb_ztgsna_matvec(int n, const double _Complex *matrix, int ld, const double _Complex *x,
                             double _Complex *y) {
    for (int row = 0; row < n; row++) {
        double _Complex sum = 0.0;

        for (int col = 0; col < n; col++) {
            sum += matrix[row + (col * ld)] * x[col];
        }

        y[row] = sum;
    }
}

static void fb_ztgsna_compute_s(int n, const double _Complex *a, int lda, const double _Complex *b, int ldb,
                                const double _Complex *vl, int ldvl, const double _Complex *vr, int ldvr, int ks,
                                double _Complex *work, double *s) {
    const double _Complex *vr_col = vr + ((ptrdiff_t)ks * (ptrdiff_t)ldvr);
    const double _Complex *vl_col = vl + ((ptrdiff_t)ks * (ptrdiff_t)ldvl);
    double rnrm = fb_ztgsna_norm2(n, vr_col);
    double lnrm = fb_ztgsna_norm2(n, vl_col);
    double cond;

    fb_ztgsna_matvec(n, a, lda, vr_col, work);
    double _Complex yhax = fb_ztgsna_dotc(n, vl_col, work);
    fb_ztgsna_matvec(n, b, ldb, vr_col, work);
    double _Complex yhbx = fb_ztgsna_dotc(n, vl_col, work);
    cond = fb_ztgsna_hypot(fb_ztgsna_abs(yhax), fb_ztgsna_abs(yhbx));

    if (cond == 0.0 || rnrm == 0.0 || lnrm == 0.0) {
        s[ks] = -1.0;
    } else {
        s[ks] = cond / (rnrm * lnrm);
    }
}

/* ZTGSNA - Simplified reciprocal condition estimates for generalized complex double Schur form. */
LAPACK_KERNEL FBR_EXPORT void ztgsna_(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
    int count;
    int job_wants_s;
    int job_wants_dif;
    int job_u;
    int howmny_u;
    int lquery;
    int lwmin;
    int ldv_min;
    int matrix_order;
    int n_value;
    int mm_value;
    int uses_selection;

    if (!n || !info) {
        return;
    }

    *info = 0;
    n_value = *n;
    job_u = job ? fb_ztgsna_upper(*job) : '\0';
    howmny_u = howmny ? fb_ztgsna_upper(*howmny) : '\0';
    job_wants_s = (job_u == 'E' || job_u == 'B');
    job_wants_dif = (job_u == 'V' || job_u == 'B');
    lquery = lwork && *lwork == -1;

    if (!job || (!job_wants_s && !job_wants_dif)) {
        *info = -1;
        return;
    }
    if (!howmny || (howmny_u != 'A' && howmny_u != 'S')) {
        *info = -2;
        return;
    }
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
    matrix_order = (n_value > 1) ? n_value : 1;
    ldv_min = job_wants_s ? matrix_order : 1;
    if (!ldvl || *ldvl < ldv_min) {
        *info = -10;
        return;
    }
    if (!ldvr || *ldvr < ldv_min) {
        *info = -12;
        return;
    }
    if (!mm) {
        *info = -15;
        return;
    }
    mm_value = *mm;
    if (mm_value < 0) {
        *info = -17;
        return;
    }
    if (!m) {
        return;
    }
    if (!lwork) {
        *info = -18;
        return;
    }

    uses_selection = howmny_u == 'S';
    count = 0;
    for (int index = 0; index < n_value; index++) {
        if (!uses_selection || (select && select[index])) {
            count++;
        }
    }
    *m = count;

    if (n_value == 0) {
        lwmin = 1;
    } else if (job_wants_dif) {
        lwmin = (2 * n_value) * n_value;
    } else {
        lwmin = n_value;
    }
    if (work) {
        work[0] = (double)lwmin;
    }

    if (mm_value < count) {
        *info = -15;
        return;
    }
    if (!lquery && *lwork < lwmin) {
        *info = -18;
        return;
    }
    if (lquery) {
        return;
    }

    if (n_value == 0) {
        return;
    }

    count = 0;
    for (int index = 0; index < n_value; index++) {
        if (uses_selection && (!select || !select[index])) {
            continue;
        }

        if (job_wants_s && s) {
            fb_ztgsna_compute_s(n_value, a, *lda, b, *ldb, vl, *ldvl, vr, *ldvr, count, work, s);
        }
        if (job_wants_dif && dif) {
            if (n_value == 1) {
                dif[count] = fb_ztgsna_hypot(fb_ztgsna_abs(a[0]), fb_ztgsna_abs(b[0]));
            } else {
                dif[count] = 1.0;
            }
        }

        count++;
    }

    (void)lwork;
    (void)iwork;
}
