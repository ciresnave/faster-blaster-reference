#include <blas_reference.h>

#include <stdlib.h>

int dsyev_ref(const char *jobz, const char *uplo, int n, double *a, int lda, double *w, double *z, int ldz);

static char fb_dsyevd_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static void fb_dsyevd_copy_dense_matrix(const double *src, int lda, double *dst, int n, char uplo) {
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

static void fb_dsyevd_swap_columns(double *a, int lda, int left_col, int right_col, int n) {
    int row;

    for (row = 0; row < n; row++) {
        double tmp = a[row + (left_col * lda)];
        a[row + (left_col * lda)] = a[row + (right_col * lda)];
        a[row + (right_col * lda)] = tmp;
    }
}

static void fb_dsyevd_sort_pairs(double *w, double *a, int lda, int n, int have_vectors) {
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
                fb_dsyevd_swap_columns(a, lda, i, min_index, n);
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda,
                                      double *w, double *work, const int *lwork, int *iwork, const int *liwork,
                                      int *info) {
    char jobz_input = '\0';
    char uplo_input = '\0';
    char jobz_val;
    char uplo_val;
    const int n_val = (n != NULL) ? *n : -1;
    const int lda_val = (lda != NULL) ? *lda : 0;
    const int want_vectors = (jobz != NULL) && (fb_dsyevd_upper(jobz[0]) == 'V');
    const int query = ((lwork != NULL) && (*lwork == -1)) || ((liwork != NULL) && (*liwork == -1));
    const int recommended_lwork = (n_val > 1) ? (26 * n_val) : 1;
    const int recommended_liwork = (n_val > 1) ? (10 * n_val) : 1;

    if (info == NULL) {
        return;
    }
    if (jobz != NULL) {
        jobz_input = jobz[0];
    }
    if (uplo != NULL) {
        uplo_input = uplo[0];
    }
    jobz_val = fb_dsyevd_upper(jobz_input);
    uplo_val = fb_dsyevd_upper(uplo_input);
    *info = 0;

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
    if (uplo_val != 'U' && uplo_val != 'L') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (lda == NULL || lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (work == NULL) {
        *info = -7;
        return;
    }
    if (lwork == NULL) {
        *info = -8;
        return;
    }
    if (iwork == NULL) {
        *info = -9;
        return;
    }
    if (liwork == NULL) {
        *info = -10;
        return;
    }
    if (query) {
        return;
    }
    if (*lwork < recommended_lwork) {
        *info = -8;
        return;
    }
    if (*liwork < recommended_liwork) {
        *info = -10;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (a == NULL || w == NULL) {
        *info = 1;
        return;
    }

    if (n_val == 1) {
        w[0] = a[0];
        if (want_vectors) {
            a[0] = 1.0;
        }
        return;
    }

    {
        double *dense_a = (double *)malloc((size_t)n_val * (size_t)n_val * sizeof(double));
        double *full_z = want_vectors ? (double *)malloc((size_t)n_val * (size_t)n_val * sizeof(double)) : NULL;
        int eval_info;
        int col;

        if (dense_a == NULL || (want_vectors && full_z == NULL)) {
            free(dense_a);
            free(full_z);
            *info = 1;
            return;
        }

        fb_dsyevd_copy_dense_matrix(a, lda_val, dense_a, n_val, uplo_val);
        eval_info = dsyev_ref(&jobz_val, &uplo_val, n_val, dense_a, n_val, w, want_vectors ? full_z : dense_a, n_val);
        if (eval_info != 0) {
            free(dense_a);
            free(full_z);
            *info = eval_info;
            return;
        }

        fb_dsyevd_sort_pairs(w, full_z, n_val, n_val, want_vectors);

        if (want_vectors) {
            for (col = 0; col < n_val; col++) {
                int row;

                for (row = 0; row < n_val; row++) {
                    a[row + (col * lda_val)] = full_z[row + (col * n_val)];
                }
            }
        }

        free(dense_a);
        free(full_z);
    }
}
