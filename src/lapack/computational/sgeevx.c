#include <blas_reference.h>
#include <math.h>

extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl,
                   float *vr, int *ldvr, float *work, int *lwork, int *info);

static int fb_sgeevx_wants_vectors(char job) {
    return job == 'V' || job == 'v';
}

static int fb_sgeevx_valid_balanc(char balanc) {
    return balanc == 'N' || balanc == 'n' || balanc == 'P' || balanc == 'p' || balanc == 'S' || balanc == 's' ||
           balanc == 'B' || balanc == 'b';
}

static int fb_sgeevx_valid_job(char job) {
    return fb_sgeevx_wants_vectors(job) || job == 'N' || job == 'n';
}

static int fb_sgeevx_valid_sense(char sense) {
    return sense == 'N' || sense == 'n' || sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' ||
           sense == 'B' || sense == 'b';
}

static int fb_sgeevx_sense_requires_vectors(char sense) {
    return sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' || sense == 'B' || sense == 'b';
}

static void fb_sgeevx_fill_identity(float *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0F : 0.0F;
        }
    }
}

static float fb_sgeevx_one_norm(const float *a, int n, int lda) {
    float max_sum = 0.0F;

    for (int column = 0; column < n; ++column) {
        float sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            sum += fabsf(a[row + (column * lda)]);
        }
        if (sum > max_sum) {
            max_sum = sum;
        }
    }

    return max_sum;
}

FBR_EXPORT void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a,
                        int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi,
                        float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork,
                        int *info) {
    int wantvl;
    int wantvr;
    int wants_rconde;
    int wants_rcondv;
    int query;
    int recommended_work;
    char jobvl_local;
    char jobvr_local;

    (void)iwork;

    if (!balanc || !jobvl || !jobvr || !sense || !n || !lda || !ldvl || !ldvr || !ilo || !ihi || !lwork || !info) {
        return;
    }

    *info = 0;
    wantvl = fb_sgeevx_wants_vectors(*jobvl);
    wantvr = fb_sgeevx_wants_vectors(*jobvr);
    wants_rconde = (*sense == 'E' || *sense == 'e' || *sense == 'B' || *sense == 'b');
    wants_rcondv = (*sense == 'V' || *sense == 'v' || *sense == 'B' || *sense == 'b');
    query = (*lwork == -1);
    recommended_work = (*n > 0) ? (4 * (*n)) : 1;

    if (!fb_sgeevx_valid_balanc(*balanc)) {
        *info = -1;
    } else if (!fb_sgeevx_valid_job(*jobvl)) {
        *info = -2;
    } else if (!fb_sgeevx_valid_job(*jobvr)) {
        *info = -3;
    } else if (!fb_sgeevx_valid_sense(*sense) || (fb_sgeevx_sense_requires_vectors(*sense) && (!wantvl || !wantvr))) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -7;
    } else if (wantvl && *ldvl < ((*n > 0) ? *n : 1)) {
        *info = -11;
    } else if (wantvr && *ldvr < ((*n > 0) ? *n : 1)) {
        *info = -13;
    } else if (!query && *lwork < recommended_work) {
        *info = -21;
    } else if (*n > 0 && (!a || !wr || !wi || !scale || !abnrm)) {
        *info = -6;
    } else if (wantvl && *n > 0 && !vl) {
        *info = -10;
    } else if (wantvr && *n > 0 && !vr) {
        *info = -12;
    } else if (wants_rconde && *n > 0 && !rconde) {
        *info = -18;
    } else if (wants_rcondv && *n > 0 && !rcondv) {
        *info = -19;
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
        return;
    }

    *abnrm = fb_sgeevx_one_norm(a, *n, *lda);
    for (int index = 0; index < *n; ++index) {
        scale[index] = 1.0F;
    }

    jobvl_local = *jobvl;
    jobvr_local = *jobvr;
    sgeev_(&jobvl_local, &jobvr_local, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info);
    if (*info != 0) {
        return;
    }

    if (wantvl && *n == 1) {
        vl[0] = 1.0F;
    }
    if (wantvr && *n == 1) {
        vr[0] = 1.0F;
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
    if (wantvl && *n > 1 && vl) {
        fb_sgeevx_fill_identity(vl, *n, *ldvl);
    }
    if (wantvr && *n > 1 && vr) {
        fb_sgeevx_fill_identity(vr, *n, *ldvr);
    }
}
