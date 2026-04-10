#include <blas_reference.h>

#include <stddef.h>
#include <stdlib.h>

extern void sstebz_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, const float *abstol, const float *d, const float *e, int *m, int *nsplit, float *w,
                    int *iblock, int *isplit, float *work, int *iwork, int *info);
extern void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                    const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info);

static char fb_cstegr_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static void fb_cstegr_sort_results(int m, float *w, float _Complex *z, int ldz, int *iblock) {
    for (int i = 0; i < m - 1; i++) {
        int min_index = i;

        for (int j = i + 1; j < m; j++) {
            if (w[j] < w[min_index]) {
                min_index = j;
            }
        }

        if (min_index != i) {
            float tmp_w = w[i];
            int tmp_block = iblock[i];

            w[i] = w[min_index];
            w[min_index] = tmp_w;
            iblock[i] = iblock[min_index];
            iblock[min_index] = tmp_block;

            for (int row = 0; row < ldz; row++) {
                const ptrdiff_t left = row + ((ptrdiff_t)i * ldz);
                const ptrdiff_t right = row + ((ptrdiff_t)min_index * ldz);
                const float _Complex tmp_z = z[left];
                z[left] = z[right];
                z[right] = tmp_z;
            }
        }
    }
}

static void fb_cstegr_fill_support(int m, const int *iblock, const int *isplit, int *isuppz) {
    for (int i = 0; i < m; i++) {
        const int block_index = iblock[i] - 1;
        const int block_start = (block_index > 0) ? isplit[block_index - 1] : 0;
        const int block_end = isplit[block_index] - 1;

        isuppz[(2 * i)] = block_start + 1;
        isuppz[(2 * i) + 1] = block_end + 1;
    }
}

LAPACK_KERNEL FBR_EXPORT void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu,
                                      int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz,
                                      int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    const char jobz_val = fb_cstegr_upper((jobz != NULL) ? jobz[0] : (char)0);
    const char range_val = fb_cstegr_upper((range != NULL) ? range[0] : (char)0);
    const int n_val = (n != NULL) ? *n : -1;
    const int want_vectors = (jobz_val == 'V');
    const int query = ((lwork != NULL) && (*lwork == -1)) || ((liwork != NULL) && (*liwork == -1));
    const int recommended_lwork = (n_val > 1) ? (18 * n_val) : 1;
    const int recommended_liwork = (n_val > 1) ? (10 * n_val) : 1;
    int ldz_val = 1;

    if (info == NULL) {
        return;
    }
    *info = 0;
    if (m != NULL) {
        *m = 0;
    }
    if (work != NULL) {
        work[0] = (float)recommended_lwork;
    }
    if (iwork != NULL) {
        iwork[0] = recommended_liwork;
    }

    if (jobz_val != 'N' && jobz_val != 'V') {
        *info = -1;
        return;
    }
    if (range_val != 'A' && range_val != 'V' && range_val != 'I') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (range_val == 'V') {
        if (vl == NULL) {
            *info = -6;
            return;
        }
        if (vu == NULL || *vu <= *vl) {
            *info = -7;
            return;
        }
    }
    if (range_val == 'I') {
        if (il == NULL || *il < 1 || *il > ((n_val > 0) ? n_val : 1)) {
            *info = -8;
            return;
        }
        if (iu == NULL || *iu < *il || *iu > n_val) {
            *info = -9;
            return;
        }
    }
    if (want_vectors) {
        if (ldz == NULL) {
            *info = -14;
            return;
        }
        ldz_val = *ldz;
        if (ldz_val < ((n_val > 0) ? n_val : 1)) {
            *info = -14;
            return;
        }
    }
    if (work == NULL || lwork == NULL) {
        *info = -17;
        return;
    }
    if (iwork == NULL || liwork == NULL) {
        *info = -19;
        return;
    }
    if (query) {
        return;
    }
    if (*lwork < recommended_lwork) {
        *info = -17;
        return;
    }
    if (*liwork < recommended_liwork) {
        *info = -19;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL || w == NULL) {
        *info = 1;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = 1;
        return;
    }
    if (want_vectors && (z == NULL || isuppz == NULL)) {
        *info = 1;
        return;
    }

    if (n_val == 1) {
        int selected = 0;

        if (range_val == 'A') {
            selected = 1;
        } else if (range_val == 'V') {
            selected = (*vl < d[0] && d[0] <= *vu);
        } else {
            selected = (*il <= 1 && 1 <= *iu);
        }

        if (selected) {
            *m = 1;
            w[0] = d[0];
            if (want_vectors) {
                z[0] = 1.0F;
                isuppz[0] = 1;
                isuppz[1] = 1;
            }
        }
        return;
    }

    {
        const char order_val = want_vectors ? 'B' : 'E';
        const float abstol_val = (abstol != NULL) ? *abstol : 0.0F;
        int m_val = 0;
        int nsplit = 0;
        int *iblock = (int *)malloc((size_t)n_val * sizeof(int));
        int *isplit = (int *)malloc((size_t)n_val * sizeof(int));
        float *stebz_work = (float *)malloc((size_t)(4 * n_val) * sizeof(float));
        int *stebz_iwork = (int *)malloc((size_t)(3 * n_val) * sizeof(int));

        if (iblock == NULL || isplit == NULL || stebz_work == NULL || stebz_iwork == NULL) {
            free(iblock);
            free(isplit);
            free(stebz_work);
            free(stebz_iwork);
            *info = 1;
            return;
        }

        sstebz_(&range_val, &order_val, n, vl, vu, il, iu, &abstol_val, d, e, &m_val, &nsplit, w, iblock, isplit,
                stebz_work, stebz_iwork, info);
        free(stebz_work);
        free(stebz_iwork);

        if (*info != 0) {
            free(iblock);
            free(isplit);
            return;
        }

        *m = m_val;
        if (!want_vectors || m_val == 0) {
            free(iblock);
            free(isplit);
            return;
        }

        {
            float *stein_work = (float *)malloc((size_t)(5 * n_val) * sizeof(float));
            int *stein_iwork = (int *)malloc((size_t)n_val * sizeof(int));
            int *ifail = (int *)malloc((size_t)m_val * sizeof(int));

            if (stein_work == NULL || stein_iwork == NULL || ifail == NULL) {
                free(stein_work);
                free(stein_iwork);
                free(ifail);
                free(iblock);
                free(isplit);
                *info = 1;
                return;
            }

            cstein_(n, d, e, &m_val, w, iblock, isplit, z, ldz, stein_work, stein_iwork, ifail, info);
            free(stein_work);
            free(stein_iwork);
            free(ifail);

            if (*info == 0) {
                fb_cstegr_sort_results(m_val, w, z, ldz_val, iblock);
                fb_cstegr_fill_support(m_val, iblock, isplit, isuppz);
            }
        }

        free(iblock);
        free(isplit);
    }
}

