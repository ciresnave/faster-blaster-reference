#include <blas_reference.h>

void *malloc(size_t size);
void free(void *ptr);

int dsyev_ref(const char *jobz, const char *uplo, int n, double *a, int lda, double *w, double *z, int ldz);

static char fb_dsyevr_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static void fb_dsyevr_copy_dense_matrix(const double *src, int lda, double *dst, int n, char uplo) {
    int row;
    int col;

    for (col = 0; col < n; col++) {
        for (row = 0; row < n; row++) {
            if (uplo == 'U') {
                dst[row + (col * n)] = (row <= col) ? src[row + (col * lda)] : src[col + (row * lda)];
            } else {
                dst[row + (col * n)] = (row >= col) ? src[row + (col * lda)] : src[col + (row * lda)];
            }
        }
    }
}

static void fb_dsyevr_swap_columns(double *z, int ldz, int left_col, int right_col, int n) {
    int row;

    for (row = 0; row < n; row++) {
        double tmp = z[row + (left_col * ldz)];
        z[row + (left_col * ldz)] = z[row + (right_col * ldz)];
        z[row + (right_col * ldz)] = tmp;
    }
}

static void fb_dsyevr_sort_pairs(double *w, double *z, int ldz, int n, int have_vectors) {
    int i;

    for (i = 0; i < n - 1; i++) {
        int min_index = i;
        int j;

        for (j = i + 1; j < n; j++) {
            if (w[j] < w[min_index]) {
                min_index = j;
            }
        }

        if (min_index != i) {
            double tmp = w[i];
            w[i] = w[min_index];
            w[min_index] = tmp;

            if (have_vectors) {
                fb_dsyevr_swap_columns(z, ldz, i, min_index, n);
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a,
                                      const int *lda, const double *vl, const double *vu, const int *il, const int *iu,
                                      const double *abstol, int *m, double *w, double *z, const int *ldz, int *isuppz,
                                      double *work, const int *lwork, int *iwork, const int *liwork, int *info) {
    char jobz_input = '\0';
    char range_input = '\0';
    char uplo_input = '\0';
    char jobz_val;
    char range_val;
    char uplo_val;
    const int n_val = (n != NULL) ? *n : -1;
    const int lda_val = (lda != NULL) ? *lda : 0;
    int want_vectors;
    const int query = ((lwork != NULL) && (*lwork == -1)) || ((liwork != NULL) && (*liwork == -1));
    const int recommended_lwork = (n_val > 1) ? (26 * n_val) : 1;
    const int recommended_liwork = (n_val > 1) ? (10 * n_val) : 1;
    int ldz_val = 1;

    if (info == NULL) {
        return;
    }
    if (jobz != NULL) {
        jobz_input = jobz[0];
    }
    if (range != NULL) {
        range_input = range[0];
    }
    if (uplo != NULL) {
        uplo_input = uplo[0];
    }
    jobz_val = fb_dsyevr_upper(jobz_input);
    range_val = fb_dsyevr_upper(range_input);
    uplo_val = fb_dsyevr_upper(uplo_input);
    want_vectors = (jobz_val == 'V');
    *info = 0;
    if (m != NULL) {
        *m = 0;
    }
    if (work != NULL) {
        work[0] = (double)recommended_lwork;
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
    if (uplo_val != 'U' && uplo_val != 'L') {
        *info = -3;
        return;
    }
    if (n_val < 0) {
        *info = -4;
        return;
    }
    if (lda == NULL || lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -6;
        return;
    }
    if (range_val == 'V') {
        if (vl == NULL) {
            *info = -7;
            return;
        }
        if (vu == NULL || *vu <= *vl) {
            *info = -8;
            return;
        }
    }
    if (range_val == 'I') {
        if (il == NULL || *il < 1 || *il > ((n_val > 0) ? n_val : 1)) {
            *info = -9;
            return;
        }
        if (iu == NULL || *iu < *il || *iu > n_val) {
            *info = -10;
            return;
        }
    }
    if (want_vectors) {
        if (ldz == NULL) {
            *info = -15;
            return;
        }
        ldz_val = *ldz;
        if (ldz_val < ((n_val > 0) ? n_val : 1)) {
            *info = -15;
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
        *info = -18;
        return;
    }
    if (*liwork < recommended_liwork) {
        *info = -20;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (a == NULL || w == NULL) {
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
            selected = (*vl < a[0] && a[0] <= *vu);
        } else {
            selected = (*il <= 1 && 1 <= *iu);
        }
        if (selected) {
            *m = 1;
            w[0] = a[0];
            if (want_vectors) {
                z[0] = 1.0;
                isuppz[0] = 1;
                isuppz[1] = 1;
            }
        }
        return;
    }

    {
        double *dense_a = (double *)malloc((size_t)n_val * (size_t)n_val * sizeof(double));
        double *full_z = want_vectors ? (double *)malloc((size_t)n_val * (size_t)n_val * sizeof(double)) : NULL;
        double *full_w = (double *)malloc((size_t)n_val * sizeof(double));
        const char eval_jobz = want_vectors ? 'V' : 'N';
        int eval_info;
        int selected;
        int index;

        (void)abstol;

        if (dense_a == NULL || full_w == NULL || (want_vectors && full_z == NULL)) {
            free(dense_a);
            free(full_z);
            free(full_w);
            *info = 1;
            return;
        }

        fb_dsyevr_copy_dense_matrix(a, lda_val, dense_a, n_val, uplo_val);
        eval_info =
            dsyev_ref(&eval_jobz, &uplo_val, n_val, dense_a, n_val, full_w, want_vectors ? full_z : dense_a, n_val);
        if (eval_info != 0) {
            free(dense_a);
            free(full_z);
            free(full_w);
            *info = eval_info;
            return;
        }

        fb_dsyevr_sort_pairs(full_w, full_z, n_val, n_val, want_vectors);

        if (want_vectors) {
            int support_slot;

            for (support_slot = 0; support_slot < 2 * n_val; support_slot++) {
                isuppz[support_slot] = 0;
            }
        }

        selected = 0;
        for (index = 0; index < n_val; index++) {
            int include_value = 0;

            if (range_val == 'A') {
                include_value = 1;
            } else if (range_val == 'V') {
                include_value = (*vl < full_w[index] && full_w[index] <= *vu);
            } else {
                include_value = ((index + 1) >= *il && (index + 1) <= *iu);
            }

            if (include_value) {
                w[selected] = full_w[index];
                if (want_vectors) {
                    int row;

                    for (row = 0; row < n_val; row++) {
                        z[row + (selected * ldz_val)] = full_z[row + (index * n_val)];
                    }
                    {
                        size_t support_index = ((size_t)selected) * 2U;

                        isuppz[support_index] = 1;
                        isuppz[support_index + 1] = n_val;
                    }
                }
                selected++;
            }
        }

        *m = selected;

        free(dense_a);
        free(full_z);
        free(full_w);
    }
}
