#include <blas_reference.h>

static int fb_sggevx_wants_vectors(char job) {
    return job == 'V' || job == 'v';
}

static int fb_sggevx_valid_balanc(char balanc) {
    return balanc == 'N' || balanc == 'n' || balanc == 'P' || balanc == 'p' || balanc == 'S' || balanc == 's' ||
           balanc == 'B' || balanc == 'b';
}

static int fb_sggevx_valid_job(char job) {
    return fb_sggevx_wants_vectors(job) || job == 'N' || job == 'n';
}

static int fb_sggevx_valid_sense(char sense) {
    return sense == 'N' || sense == 'n' || sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' ||
           sense == 'B' || sense == 'b';
}

static float fb_sggevx_abs(float value) {
    return (value < 0.0F) ? -value : value;
}

static void fb_sggevx_fill_identity(float *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0F : 0.0F;
        }
    }
}

static float fb_sggevx_one_norm(const float *a, int n, int lda) {
    float max_sum = 0.0F;

    for (int column = 0; column < n; ++column) {
        float sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            sum += fb_sggevx_abs(a[row + (column * lda)]);
        }
        if (sum > max_sum) {
            max_sum = sum;
        }
    }

    return max_sum;
}

LAPACK_KERNEL FBR_EXPORT void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda,
                                      float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl,
                                      int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale,
                                      float *abnrm, float *bbnrm, float *rconde, float *rcondv, float *work, int *lwork,
                                      int *iwork, int *bwork, int *info) {
    int wantvl;
    int wantvr;
    int wants_rconde;
    int wants_rcondv;
    int query;
    int recommended_work;

    (void)iwork;
    (void)bwork;

    if (!balanc || !jobvl || !jobvr || !sense || !n || !lda || !ldb || !ldvl || !ldvr || !ilo || !ihi || !lwork ||
        !info) {
        return;
    }

    *info = 0;
    wantvl = fb_sggevx_wants_vectors(*jobvl);
    wantvr = fb_sggevx_wants_vectors(*jobvr);
    wants_rconde = (*sense == 'E' || *sense == 'e' || *sense == 'B' || *sense == 'b');
    wants_rcondv = (*sense == 'V' || *sense == 'v' || *sense == 'B' || *sense == 'b');
    query = (*lwork == -1);
    recommended_work = (*n > 0) ? (8 * (*n)) : 1;

    if (!fb_sggevx_valid_balanc(*balanc)) {
        *info = -1;
    } else if (!fb_sggevx_valid_job(*jobvl)) {
        *info = -2;
    } else if (!fb_sggevx_valid_job(*jobvr)) {
        *info = -3;
    } else if (!fb_sggevx_valid_sense(*sense)) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -7;
    } else if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -9;
    } else if (wantvl && *ldvl < ((*n > 0) ? *n : 1)) {
        *info = -14;
    } else if (wantvr && *ldvr < ((*n > 0) ? *n : 1)) {
        *info = -16;
    } else if (!query && *lwork < recommended_work) {
        *info = -25;
    } else if (*n > 0 && (!a || !b || !alphar || !alphai || !beta || !lscale || !rscale || !abnrm || !bbnrm)) {
        *info = -6;
    } else if (wantvl && *n > 0 && !vl) {
        *info = -13;
    } else if (wantvr && *n > 0 && !vr) {
        *info = -15;
    } else if (wants_rconde && *n > 0 && !rconde) {
        *info = -22;
    } else if (wants_rcondv && *n > 0 && !rcondv) {
        *info = -23;
    }

    if (work) {
        work[0] = (float)recommended_work;
    }
    if (*info != 0 || query) {
        return;
    }

    *ilo = 1;
    *ihi = *n;
    if (*n == 0) {
        *abnrm = 0.0F;
        *bbnrm = 0.0F;
        return;
    }

    *abnrm = fb_sggevx_one_norm(a, *n, *lda);
    *bbnrm = fb_sggevx_one_norm(b, *n, *ldb);
    for (int index = 0; index < *n; ++index) {
        lscale[index] = 1.0F;
        rscale[index] = 1.0F;
        alphar[index] = a[index + (index * (*lda))];
        alphai[index] = 0.0F;
        beta[index] = b[index + (index * (*ldb))];
    }
    if (wantvl) {
        fb_sggevx_fill_identity(vl, *n, *ldvl);
    }
    if (wantvr) {
        fb_sggevx_fill_identity(vr, *n, *ldvr);
    }
    if (wants_rconde) {
        for (int index = 0; index < *n; ++index) {
            rconde[index] = 1.0F;
        }
    }
    if (wants_rcondv) {
        for (int index = 0; index < *n; ++index) {
            rcondv[index] = 1.0F;
        }
    }
}
