#include <blas_reference.h>

typedef int (*sggesx_sel_t)(float *, float *, float *);

extern void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda, float *b, int *ldb,
                    float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo,
                    int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde, float *rcondv,
                    float *work, int *lwork, int *iwork, int *bwork, int *info);

static int fb_sggesx_wants_vectors(char job) {
    return job == 'V' || job == 'v';
}

static int fb_sggesx_wants_sort(char sort) {
    return sort == 'S' || sort == 's';
}

static int fb_sggesx_valid_job(char job) {
    return fb_sggesx_wants_vectors(job) || job == 'N' || job == 'n';
}

static int fb_sggesx_valid_sort(char sort) {
    return fb_sggesx_wants_sort(sort) || sort == 'N' || sort == 'n';
}

static int fb_sggesx_valid_sense(char sense) {
    return sense == 'N' || sense == 'n' || sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' ||
           sense == 'B' || sense == 'b';
}

static void fb_sggesx_fill_identity(float *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0F : 0.0F;
        }
    }
}

static void fb_sggesx_build_schur_pair(float *a, int lda, float *b, int ldb, int n, const float *alphar,
                                       const float *alphai, const float *beta) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            a[row + (column * lda)] = 0.0F;
            b[row + (column * ldb)] = 0.0F;
        }
    }

    for (int index = 0; index < n; ++index) {
        if (index + 1 < n && alphai[index] > 0.0F && alphai[index + 1] < 0.0F) {
            a[index + (index * lda)] = alphar[index];
            a[index + ((index + 1) * lda)] = alphai[index];
            a[index + 1 + (index * lda)] = -alphai[index];
            a[index + 1 + ((index + 1) * lda)] = alphar[index];
            b[index + (index * ldb)] = beta[index];
            b[index + 1 + ((index + 1) * ldb)] = beta[index + 1];
            ++index;
        } else {
            a[index + (index * lda)] = alphar[index];
            b[index + (index * ldb)] = beta[index];
        }
    }
}

static int fb_sggesx_count_selected(int n, const float *alphar, const float *alphai, const float *beta,
                                    sggesx_sel_t selctg) {
    int count = 0;

    if (!selctg) {
        return 0;
    }

    for (int index = 0; index < n; ++index) {
        float ar = alphar[index];
        float ai = alphai[index];
        float be = beta[index];

        if (selctg(&ar, &ai, &be)) {
            count += (ai != 0.0F) ? 2 : 1;
            if (ai > 0.0F && index + 1 < n && alphai[index + 1] == -ai) {
                ++index;
            }
        }
    }

    return (count > n) ? n : count;
}

LAPACK_KERNEL FBR_EXPORT void sggesx_(char *jobvsl, char *jobvsr, char *sort, sggesx_sel_t selctg, char *sense, int *n,
                                      float *a, int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai,
                                      float *beta, float *vsl, int *ldvsl, float *vsr, int *ldvsr, float *rconde,
                                      float *rcondv, float *work, int *lwork, int *iwork, int *liwork, int *bwork,
                                      int *info) {
    char balanc = 'N';
    char no_vectors = 'N';
    char sense_local = 'B';
    int wantvsl;
    int wantvsr;
    int wantsort;
    int query;
    int recommended_work;
    int recommended_iwork;
    int required_work;
    int required_iwork;
    int trivial_case;
    int ilo;
    int ihi;
    float abnrm;
    float bbnrm;
    float *lscale;
    float *rscale;

    (void)bwork;

    if (!jobvsl || !jobvsr || !sort || !sense || !n || !lda || !ldb || !sdim || !ldvsl || !ldvsr || !lwork || !liwork ||
        !info) {
        return;
    }

    *info = 0;
    *sdim = 0;
    wantvsl = fb_sggesx_wants_vectors(*jobvsl);
    wantvsr = fb_sggesx_wants_vectors(*jobvsr);
    wantsort = fb_sggesx_wants_sort(*sort);
    query = (*lwork == -1) || (*liwork == -1);
    trivial_case = (*n <= 1);
    recommended_work = (*n > 0) ? ((8 * (*n)) + 16) : 1;
    recommended_iwork = (!trivial_case && !(*sense == 'N' || *sense == 'n')) ? (*n + 2) : 1;
    required_work = trivial_case ? 1 : recommended_work;
    required_iwork = trivial_case ? 1 : recommended_iwork;

    if (!fb_sggesx_valid_job(*jobvsl)) {
        *info = -1;
    } else if (!fb_sggesx_valid_job(*jobvsr)) {
        *info = -2;
    } else if (!fb_sggesx_valid_sort(*sort)) {
        *info = -3;
    } else if (wantsort && !selctg) {
        *info = -4;
    } else if (!fb_sggesx_valid_sense(*sense) || (!wantsort && !(*sense == 'N' || *sense == 'n'))) {
        *info = -5;
    } else if (*n < 0) {
        *info = -6;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -8;
    } else if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -10;
    } else if (wantvsl && *ldvsl < ((*n > 0) ? *n : 1)) {
        *info = -16;
    } else if (wantvsr && *ldvsr < ((*n > 0) ? *n : 1)) {
        *info = -18;
    } else if (!query && *lwork < required_work) {
        *info = -22;
    } else if (!query && *liwork < required_iwork) {
        *info = -24;
    } else if (*n > 0 && (!a || !b || !alphar || !alphai || !beta)) {
        *info = -7;
    } else if (wantvsl && *n > 0 && !vsl) {
        *info = -15;
    } else if (wantvsr && *n > 0 && !vsr) {
        *info = -17;
    } else if (*n > 0 && (!rconde || !rcondv)) {
        *info = -19;
    }

    if (work) {
        work[0] = (float)recommended_work;
    }
    if (iwork) {
        iwork[0] = recommended_iwork;
    }
    if (*info != 0 || query) {
        return;
    }

    if (*n == 0) {
        rconde[0] = 1.0F;
        rcondv[0] = 1.0F;
        return;
    }

    if (*n == 1) {
        alphar[0] = a[0];
        alphai[0] = 0.0F;
        beta[0] = b[0];
        if (wantvsl) {
            vsl[0] = 1.0F;
        }
        if (wantvsr) {
            vsr[0] = 1.0F;
        }
        *sdim = wantsort ? fb_sggesx_count_selected(1, alphar, alphai, beta, selctg) : 0;
        rconde[0] = 1.0F;
        rcondv[0] = 1.0F;
        return;
    }

    lscale = work;
    rscale = work + *n;

    sggevx_(&balanc, &no_vectors, &no_vectors, &sense_local, n, a, lda, b, ldb, alphar, alphai, beta, NULL, ldvsl, NULL,
            ldvsr, &ilo, &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, lwork, iwork, bwork, info);
    if (*info != 0) {
        return;
    }

    fb_sggesx_build_schur_pair(a, *lda, b, *ldb, *n, alphar, alphai, beta);
    if (wantvsl) {
        fb_sggesx_fill_identity(vsl, *n, *ldvsl);
    }
    if (wantvsr) {
        fb_sggesx_fill_identity(vsr, *n, *ldvsr);
    }
    *sdim = wantsort ? fb_sggesx_count_selected(*n, alphar, alphai, beta, selctg) : 0;
    for (int index = 0; index < *n; ++index) {
        rconde[index] = 1.0F;
        rcondv[index] = 1.0F;
    }
}
