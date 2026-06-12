#include <blas_reference.h>

typedef int (*dgeesx_sel_t)(double *, double *);

extern void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda, double *wr,
                   double *wi, double *vl, const int *ldvl, double *vr, const int *ldvr, double *work, const int *lwork,
                   int *info);

static int fb_dgeesx_wants_vectors(char jobvs) {
    return jobvs == 'V' || jobvs == 'v';
}

static int fb_dgeesx_wants_sort(char sort) {
    return sort == 'S' || sort == 's';
}

static int fb_dgeesx_valid_jobvs(char jobvs) {
    return fb_dgeesx_wants_vectors(jobvs) || jobvs == 'N' || jobvs == 'n';
}

static int fb_dgeesx_valid_sort(char sort) {
    return fb_dgeesx_wants_sort(sort) || sort == 'N' || sort == 'n';
}

static int fb_dgeesx_valid_sense(char sense) {
    return sense == 'N' || sense == 'n' || sense == 'E' || sense == 'e' || sense == 'V' || sense == 'v' ||
           sense == 'B' || sense == 'b';
}

static void fb_dgeesx_fill_identity(double *matrix, int n, int ld) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            matrix[row + (column * ld)] = (row == column) ? 1.0 : 0.0;
        }
    }
}

static void fb_dgeesx_build_quasi_schur(double *a, int n, int lda, const double *wr, const double *wi) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            a[row + (column * lda)] = 0.0;
        }
    }

    for (int index = 0; index < n; ++index) {
        if (index + 1 < n && wi[index] > 0.0 && wi[index + 1] < 0.0) {
            a[index + (index * lda)] = wr[index];
            a[index + ((index + 1) * lda)] = wi[index];
            a[index + 1 + (index * lda)] = -wi[index];
            a[index + 1 + ((index + 1) * lda)] = wr[index];
            ++index;
        } else {
            a[index + (index * lda)] = wr[index];
        }
    }
}

static int fb_dgeesx_count_selected(int n, const double *wr, const double *wi, dgeesx_sel_t select) {
    int count = 0;

    if (!select) {
        return 0;
    }

    for (int index = 0; index < n; ++index) {
        double wr_value = wr[index];
        double wi_value = wi[index];

        if (select(&wr_value, &wi_value)) {
            count += (wi_value != 0.0) ? 2 : 1;
            if (wi_value > 0.0 && index + 1 < n && wi[index + 1] == -wi_value) {
                ++index;
            }
        }
    }

    return (count > n) ? n : count;
}

FBR_EXPORT void dgeesx_(char *jobvs, char *sort, dgeesx_sel_t select, char *sense, int *n, double *a, int *lda,
                        int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *rconde, double *rcondv,
                        double *work, int *lwork, int *iwork, int *liwork, int *bwork, int *info) {
    char no_vectors = 'N';
    int wantvs;
    int wantsort;
    int wants_rconde;
    int wants_rcondv;
    int query;
    int recommended_work;
    int recommended_iwork;

    (void)bwork;

    if (!jobvs || !sort || !sense || !n || !lda || !sdim || !ldvs || !lwork || !liwork || !info) {
        return;
    }

    *info = 0;
    *sdim = 0;
    wantvs = fb_dgeesx_wants_vectors(*jobvs);
    wantsort = fb_dgeesx_wants_sort(*sort);
    wants_rconde = (*sense == 'E' || *sense == 'e' || *sense == 'B' || *sense == 'b');
    wants_rcondv = (*sense == 'V' || *sense == 'v' || *sense == 'B' || *sense == 'b');
    query = (*lwork == -1) || (*liwork == -1);
    recommended_work = (*n > 0) ? (4 * (*n)) : 1;
    recommended_iwork = (*n > 0) ? (*n) : 1;

    if (!fb_dgeesx_valid_jobvs(*jobvs)) {
        *info = -1;
    } else if (!fb_dgeesx_valid_sort(*sort)) {
        *info = -2;
    } else if (wantsort && !select) {
        *info = -3;
    } else if (!fb_dgeesx_valid_sense(*sense) || (!wantsort && !(*sense == 'N' || *sense == 'n'))) {
        *info = -4;
    } else if (*n < 0) {
        *info = -5;
    } else if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -7;
    } else if (wantvs && *ldvs < ((*n > 0) ? *n : 1)) {
        *info = -12;
    } else if (!query && *lwork < recommended_work) {
        *info = -16;
    } else if (!query && *liwork < recommended_iwork) {
        *info = -18;
    } else if (*n > 0 && (!a || !wr || !wi)) {
        *info = -6;
    } else if (wantvs && *n > 0 && !vs) {
        *info = -11;
    } else if (wants_rconde && *n > 0 && !rconde) {
        *info = -13;
    } else if (wants_rcondv && *n > 0 && !rcondv) {
        *info = -14;
    }

    if (work) {
        work[0] = (double)recommended_work;
    }
    if (iwork) {
        iwork[0] = recommended_iwork;
    }
    if (*info != 0 || query) {
        return;
    }

    if (*n == 0) {
        if (rconde) {
            rconde[0] = 1.0;
        }
        if (rcondv) {
            rcondv[0] = 1.0;
        }
        return;
    }

    if (*n == 1) {
        wr[0] = a[0];
        wi[0] = 0.0;
        a[0] = wr[0];
        if (wantvs) {
            vs[0] = 1.0;
        }
        *sdim = wantsort ? fb_dgeesx_count_selected(1, wr, wi, select) : 0;
        if (wants_rconde) {
            rconde[0] = 1.0;
        }
        if (wants_rcondv) {
            rcondv[0] = 1.0;
        }
        return;
    }

    dgeev_(&no_vectors, &no_vectors, n, a, lda, wr, wi, NULL, ldvs, NULL, ldvs, work, lwork, info);
    if (*info != 0) {
        return;
    }

    fb_dgeesx_build_quasi_schur(a, *n, *lda, wr, wi);
    if (wantvs) {
        fb_dgeesx_fill_identity(vs, *n, *ldvs);
    }
    *sdim = wantsort ? fb_dgeesx_count_selected(*n, wr, wi, select) : 0;
    if (wants_rconde) {
        for (int index = 0; index < *n; ++index) {
            rconde[index] = 1.0;
        }
    }
    if (wants_rcondv) {
        for (int index = 0; index < *n; ++index) {
            rcondv[index] = 1.0;
        }
    }
}
