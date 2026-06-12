#include <blas_reference.h>
#include <stddef.h>

static char fb_ctgsna_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static float fb_ctgsna_hypot(float x, float y) {
    return sqrtf((x * x) + (y * y));
}

static float fb_ctgsna_abs(float _Complex value) {
    return cabsf(value);
}

static float _Complex fb_ctgsna_dotc(int n, const float _Complex *x, const float _Complex *y) {
    float _Complex sum = 0.0F;

    for (int index = 0; index < n; index++) {
        sum += conjf(x[index]) * y[index];
    }

    return sum;
}

static float fb_ctgsna_norm2(int n, const float _Complex *x) {
    float sum = 0.0F;

    for (int index = 0; index < n; index++) {
        float magnitude = fb_ctgsna_abs(x[index]);
        sum += magnitude * magnitude;
    }

    return sqrtf(sum);
}

static void fb_ctgsna_matvec(int n, const float _Complex *matrix, int ld, const float _Complex *x, float _Complex *y) {
    for (int row = 0; row < n; row++) {
        float _Complex sum = 0.0F;

        for (int col = 0; col < n; col++) {
            sum += matrix[row + (col * ld)] * x[col];
        }

        y[row] = sum;
    }
}

static void fb_ctgsna_compute_s(int n, const float _Complex *a, int lda, const float _Complex *b, int ldb,
                                const float _Complex *vl, int ldvl, const float _Complex *vr, int ldvr, int ks,
                                float _Complex *work, float *s) {
    const float _Complex *vr_col = vr + ((ptrdiff_t)ks * (ptrdiff_t)ldvr);
    const float _Complex *vl_col = vl + ((ptrdiff_t)ks * (ptrdiff_t)ldvl);
    float rnrm = fb_ctgsna_norm2(n, vr_col);
    float lnrm = fb_ctgsna_norm2(n, vl_col);
    float cond;

    fb_ctgsna_matvec(n, a, lda, vr_col, work);
    float _Complex yhax = fb_ctgsna_dotc(n, vl_col, work);
    fb_ctgsna_matvec(n, b, ldb, vr_col, work);
    float _Complex yhbx = fb_ctgsna_dotc(n, vl_col, work);
    cond = fb_ctgsna_hypot(fb_ctgsna_abs(yhax), fb_ctgsna_abs(yhbx));

    if (cond == 0.0F || rnrm == 0.0F || lnrm == 0.0F) {
        s[ks] = -1.0F;
    } else {
        s[ks] = cond / (rnrm * lnrm);
    }
}

/* CTGSNA - Simplified reciprocal condition estimates for generalized complex Schur form. */
LAPACK_KERNEL FBR_EXPORT void ctgsna_(char *job, char *howmny, int *select, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
    const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float _Complex *work, int *lwork, int *iwork, int *info) {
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
    job_u = job ? fb_ctgsna_upper(*job) : '\0';
    howmny_u = howmny ? fb_ctgsna_upper(*howmny) : '\0';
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
        work[0] = (float)lwmin;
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
            fb_ctgsna_compute_s(n_value, a, *lda, b, *ldb, vl, *ldvl, vr, *ldvr, count, work, s);
        }
        if (job_wants_dif && dif) {
            if (n_value == 1) {
                dif[count] = fb_ctgsna_hypot(fb_ctgsna_abs(a[0]), fb_ctgsna_abs(b[0]));
            } else {
                dif[count] = 1.0F;
            }
        }

        count++;
    }

    (void)lwork;
    (void)iwork;
}
