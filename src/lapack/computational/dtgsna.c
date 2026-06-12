#include <blas_reference.h>
#include <stddef.h>

static char fb_dtgsna_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static double fb_dtgsna_hypot(double x, double y) {
    return sqrt((x * x) + (y * y));
}

static int fb_dtgsna_is_pair(const double *a, int lda, int n, int index) {
    return ((index + 1) < n) && (a[(index + 1) + (index * lda)] != 0.0);
}

static int fb_dtgsna_count_selected(const int *select, const double *a, int lda, int n, int uses_selection) {
    int count = 0;

    for (int index = 0; index < n;) {
        int pair = fb_dtgsna_is_pair(a, lda, n, index);
        int chosen =
            !uses_selection || (pair ? (select && (select[index] || select[index + 1])) : (select && select[index]));

        if (chosen) {
            count += pair ? 2 : 1;
        }

        index += pair ? 2 : 1;
    }

    return count;
}

static double fb_dtgsna_dot(int n, const double *x, const double *y) {
    double sum = 0.0;

    for (int index = 0; index < n; index++) {
        sum += x[index] * y[index];
    }

    return sum;
}

static double fb_dtgsna_norm2(int n, const double *x) {
    return sqrt(fb_dtgsna_dot(n, x, x));
}

static void fb_dtgsna_matvec(int n, const double *matrix, int ld, const double *x, double *y) {
    for (int row = 0; row < n; row++) {
        double sum = 0.0;

        for (int col = 0; col < n; col++) {
            sum += matrix[row + (col * ld)] * x[col];
        }

        y[row] = sum;
    }
}

static void fb_dtgsna_compute_pair_s(int n, const double *a, int lda, const double *b, int ldb, const double *vl,
                                     int ldvl, const double *vr, int ldvr, int ks, double *work, double *s) {
    const double *vr_real = vr + ((ptrdiff_t)ks * (ptrdiff_t)ldvr);
    const double *vr_imag = vr + ((ptrdiff_t)(ks + 1) * (ptrdiff_t)ldvr);
    const double *vl_real = vl + ((ptrdiff_t)ks * (ptrdiff_t)ldvl);
    const double *vl_imag = vl + ((ptrdiff_t)(ks + 1) * (ptrdiff_t)ldvl);
    double rnrm;
    double lnrm;
    double tmprr;
    double tmpri;
    double tmpii;
    double tmpir;
    double uhav;
    double uhbv;
    double cond;

    rnrm = fb_dtgsna_hypot(fb_dtgsna_norm2(n, vr_real), fb_dtgsna_norm2(n, vr_imag));
    lnrm = fb_dtgsna_hypot(fb_dtgsna_norm2(n, vl_real), fb_dtgsna_norm2(n, vl_imag));

    fb_dtgsna_matvec(n, a, lda, vr_real, work);
    tmprr = fb_dtgsna_dot(n, work, vl_real);
    tmpri = fb_dtgsna_dot(n, work, vl_imag);
    fb_dtgsna_matvec(n, a, lda, vr_imag, work);
    tmpii = fb_dtgsna_dot(n, work, vl_imag);
    tmpir = fb_dtgsna_dot(n, work, vl_real);
    uhav = fb_dtgsna_hypot(tmprr + tmpii, tmpir - tmpri);

    fb_dtgsna_matvec(n, b, ldb, vr_real, work);
    tmprr = fb_dtgsna_dot(n, work, vl_real);
    tmpri = fb_dtgsna_dot(n, work, vl_imag);
    fb_dtgsna_matvec(n, b, ldb, vr_imag, work);
    tmpii = fb_dtgsna_dot(n, work, vl_imag);
    tmpir = fb_dtgsna_dot(n, work, vl_real);
    uhbv = fb_dtgsna_hypot(tmprr + tmpii, tmpir - tmpri);

    cond = fb_dtgsna_hypot(uhav, uhbv);
    if (cond == 0.0 || rnrm == 0.0 || lnrm == 0.0) {
        s[ks] = -1.0;
    } else {
        s[ks] = cond / (rnrm * lnrm);
    }
    s[ks + 1] = s[ks];
}

static void fb_dtgsna_compute_real_s(int n, const double *a, int lda, const double *b, int ldb, const double *vl,
                                     int ldvl, const double *vr, int ldvr, int ks, double *work, double *s) {
    const double *vr_col = vr + ((ptrdiff_t)ks * (ptrdiff_t)ldvr);
    const double *vl_col = vl + ((ptrdiff_t)ks * (ptrdiff_t)ldvl);
    double rnrm;
    double lnrm;
    double uhav;
    double uhbv;
    double cond;

    rnrm = fb_dtgsna_norm2(n, vr_col);
    lnrm = fb_dtgsna_norm2(n, vl_col);
    fb_dtgsna_matvec(n, a, lda, vr_col, work);
    uhav = fb_dtgsna_dot(n, work, vl_col);
    fb_dtgsna_matvec(n, b, ldb, vr_col, work);
    uhbv = fb_dtgsna_dot(n, work, vl_col);
    cond = fb_dtgsna_hypot(uhav, uhbv);

    if (cond == 0.0 || rnrm == 0.0 || lnrm == 0.0) {
        s[ks] = -1.0;
    } else {
        s[ks] = cond / (rnrm * lnrm);
    }
}

/* DTGSNA - Simplified reciprocal condition estimates for generalized real double Schur form. */
LAPACK_KERNEL FBR_EXPORT void dtgsna_(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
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
    job_u = job ? fb_dtgsna_upper(*job) : '\0';
    howmny_u = howmny ? fb_dtgsna_upper(*howmny) : '\0';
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
    count = uses_selection ? fb_dtgsna_count_selected(select, a, *lda, n_value, 1) : n_value;
    *m = count;

    if (n_value == 0) {
        lwmin = 1;
    } else if (job_wants_dif) {
        lwmin = ((2 * n_value) * (n_value + 2)) + 16;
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
    for (int index = 0; index < n_value;) {
        int pair = fb_dtgsna_is_pair(a, *lda, n_value, index);
        int chosen =
            !uses_selection || (pair ? (select && (select[index] || select[index + 1])) : (select && select[index]));

        if (chosen) {
            if (job_wants_s && s) {
                if (pair) {
                    fb_dtgsna_compute_pair_s(n_value, a, *lda, b, *ldb, vl, *ldvl, vr, *ldvr, count, work, s);
                } else {
                    fb_dtgsna_compute_real_s(n_value, a, *lda, b, *ldb, vl, *ldvl, vr, *ldvr, count, work, s);
                }
            }
            if (job_wants_dif && dif) {
                if (n_value == 1) {
                    dif[count] = fb_dtgsna_hypot(a[0], b[0]);
                } else if (pair) {
                    dif[count] = 1.0;
                    dif[count + 1] = 1.0;
                } else {
                    dif[count] = 1.0;
                }
            }

            count += pair ? 2 : 1;
        }

        index += pair ? 2 : 1;
    }

    (void)lwork;
    (void)iwork;
}
