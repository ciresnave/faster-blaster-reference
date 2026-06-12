#include <blas_reference.h>

#include <stdlib.h>

static int fb_dsyev_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_dsyev_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_dsyev_min_lwork(int n) {
    if (n <= 1) {
        return 1;
    }
    return (3 * n) - 1;
}

static void fb_dsyev_query_optimal_workspace(const char *jobz, const char *uplo, int n, int *optimal_lwork,
                                             int *optimal_liwork) {
    int query_lwork = -1;
    int query_liwork = -1;
    int query_n = (n > 1) ? n : 1;
    int query_lda = query_n;
    int query_info = 0;
    double query_a[1] = {0.0};
    double query_w[1] = {0.0};
    double work_query[1] = {1.0};
    int iwork_query[1] = {1};

    *optimal_lwork = fb_dsyev_min_lwork(n);
    *optimal_liwork = 1;

    if (n > 1) {
        dsyevd_(jobz, uplo, &query_n, query_a, &query_lda, query_w, work_query, &query_lwork, iwork_query,
                &query_liwork, &query_info);
        if (query_info == 0) {
            if ((int)work_query[0] > *optimal_lwork) {
                *optimal_lwork = (int)work_query[0];
            }
            if (iwork_query[0] > *optimal_liwork) {
                *optimal_liwork = iwork_query[0];
            }
        }
    }
}

static void fb_dsyev_copy_symmetric_matrix(const double *src, int lda, double *dst, int n, char uplo) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if (uplo == 'U' || uplo == 'u') {
                dst[row + (col * n)] = (row <= col) ? src[row + (col * lda)] : src[col + (row * lda)];
            } else {
                dst[row + (col * n)] = (row >= col) ? src[row + (col * lda)] : src[col + (row * lda)];
            }
        }
    }
}

static void fb_dsyev_swap_columns(double *vectors, int ldz, int left_col, int right_col, int n) {
    for (int row = 0; row < n; ++row) {
        const double tmp = vectors[row + (left_col * ldz)];
        vectors[row + (left_col * ldz)] = vectors[row + (right_col * ldz)];
        vectors[row + (right_col * ldz)] = tmp;
    }
}

static void fb_dsyev_sort_pairs(double *w, double *vectors, int ldz, int n, int have_vectors) {
    for (int i = 0; i < n - 1; ++i) {
        int min_index = i;

        for (int j = i + 1; j < n; ++j) {
            if (w[j] < w[min_index]) {
                min_index = j;
            }
        }

        if (min_index != i) {
            const double tmp = w[i];
            w[i] = w[min_index];
            w[min_index] = tmp;

            if (have_vectors) {
                fb_dsyev_swap_columns(vectors, ldz, i, min_index, n);
            }
        }
    }
}

int dsyev_ref(const char *jobz, const char *uplo, int n, double *a, int lda, double *w, double *z, int ldz) {
    const int want_vectors = (*jobz == 'V' || *jobz == 'v');
    double *matrix = NULL;

    if (!fb_dsyev_valid_jobz(*jobz)) {
        return -1;
    }
    if (!fb_dsyev_valid_uplo(*uplo)) {
        return -2;
    }
    if (n < 0) {
        return -3;
    }
    if (lda < ((n > 0) ? n : 1)) {
        return -5;
    }
    if (want_vectors && (z == NULL || ldz < ((n > 0) ? n : 1))) {
        return -8;
    }
    if (n == 0) {
        return 0;
    }
    if (a == NULL || w == NULL) {
        return 1;
    }
    if (n == 1) {
        w[0] = a[0];
        if (want_vectors) {
            z[0] = 1.0;
        }
        return 0;
    }

    matrix = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n);
    if (matrix == NULL) {
        return -100;
    }

    fb_dsyev_copy_symmetric_matrix(a, lda, matrix, n, *uplo);

    if (want_vectors) {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                z[row + (col * ldz)] = (row == col) ? 1.0 : 0.0;
            }
        }
    }

    for (int iter = 0; iter < 128; ++iter) {
        double off_diag_norm = 0.0;

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < col; ++row) {
                const double value = matrix[row + (col * n)];
                off_diag_norm += value * value;
            }
        }

        if (sqrt(off_diag_norm) <= 1.0E-12) {
            break;
        }

        for (int left = 0; left < n - 1; ++left) {
            for (int right = left + 1; right < n; ++right) {
                const double aii = matrix[left + (left * n)];
                const double ajj = matrix[right + (right * n)];
                const double aij = matrix[left + (right * n)];

                if (fabs(aij) <= 1.0E-15) {
                    continue;
                }

                const double theta = 0.5 * atan2(2.0 * aij, ajj - aii);
                const double c = cos(theta);
                const double s = sin(theta);

                for (int index = 0; index < n; ++index) {
                    if (index == left || index == right) {
                        continue;
                    }

                    const double xil = matrix[index + (left * n)];
                    const double xir = matrix[index + (right * n)];
                    const double new_left = (c * xil) - (s * xir);
                    const double new_right = (s * xil) + (c * xir);

                    matrix[index + (left * n)] = new_left;
                    matrix[left + (index * n)] = new_left;
                    matrix[index + (right * n)] = new_right;
                    matrix[right + (index * n)] = new_right;
                }

                matrix[left + (left * n)] = ((c * c) * aii) - ((2.0 * s * c) * aij) + ((s * s) * ajj);
                matrix[right + (right * n)] = ((s * s) * aii) + ((2.0 * s * c) * aij) + ((c * c) * ajj);
                matrix[left + (right * n)] = 0.0;
                matrix[right + (left * n)] = 0.0;

                if (want_vectors) {
                    for (int row = 0; row < n; ++row) {
                        const double z_left = z[row + (left * ldz)];
                        const double z_right = z[row + (right * ldz)];
                        z[row + (left * ldz)] = (c * z_left) - (s * z_right);
                        z[row + (right * ldz)] = (s * z_left) + (c * z_right);
                    }
                }
            }
        }
    }

    for (int index = 0; index < n; ++index) {
        w[index] = matrix[index + (index * n)];
    }

    fb_dsyev_sort_pairs(w, z, ldz, n, want_vectors);

    free(matrix);

    return 0;
}

FBR_EXPORT void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork,
                       int *info) {
    const int nn = (n != NULL) ? *n : -1;
    const int lda_val = (lda != NULL) ? *lda : 0;
    const int min_lwork = fb_dsyev_min_lwork(nn);
    int optimal_lwork = min_lwork;
    int optimal_liwork = 1;

    if (info == NULL) {
        return;
    }

    *info = 0;

    if (jobz == NULL || !fb_dsyev_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (uplo == NULL || !fb_dsyev_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (lda == NULL || lda_val < ((nn > 0) ? nn : 1)) {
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

    fb_dsyev_query_optimal_workspace(jobz, uplo, nn, &optimal_lwork, &optimal_liwork);

    work[0] = (double)optimal_lwork;
    if (*lwork == -1) {
        return;
    }
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (nn == 0) {
        return;
    }
    if (a == NULL || w == NULL) {
        *info = 1;
        return;
    }

    *info = dsyev_ref(jobz, uplo, nn, a, lda_val, w, a, lda_val);
}
