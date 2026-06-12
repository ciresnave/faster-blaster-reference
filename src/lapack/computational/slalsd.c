/* slalsd - dense-SVD reference fallback for bidiagonal least squares */
#include <blas_reference.h>
#include <lapack_forward_decls.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static void slalsd_build_dense_matrix(char uplo, int n, const float *d, const float *e, float *dense) {
    memset(dense, 0, (size_t)n * (size_t)n * sizeof(float));
    for (int index = 0; index < n; ++index) {
        dense[index + index * n] = d[index];
        if (index + 1 >= n) {
            continue;
        }
        if (uplo == 'U' || uplo == 'u') {
            dense[index + (index + 1) * n] = e[index];
        } else {
            dense[index + 1 + index * n] = e[index];
        }
    }
}

static int slalsd_query_to_int(float query_value) {
    int size = (int)ceilf(query_value);
    return (size > 0) ? size : 1;
}

static void slalsd_full_rank_bidiagonal_solve(char uplo, int n, int nrhs, const float *diag, const float *offdiag,
                                              float *b, int ldb) {
    if (uplo == 'U' || uplo == 'u') {
        for (int rhs_index = 0; rhs_index < nrhs; ++rhs_index) {
            for (int row_index = n - 1; row_index >= 0; --row_index) {
                float rhs_value = b[row_index + rhs_index * ldb];

                if (row_index + 1 < n) {
                    rhs_value -= offdiag[row_index] * b[row_index + 1 + rhs_index * ldb];
                }

                b[row_index + rhs_index * ldb] = rhs_value / diag[row_index];
            }
        }
        return;
    }

    for (int rhs_index = 0; rhs_index < nrhs; ++rhs_index) {
        for (int row_index = 0; row_index < n; ++row_index) {
            float rhs_value = b[row_index + rhs_index * ldb];

            if (row_index > 0) {
                rhs_value -= offdiag[row_index - 1] * b[row_index - 1 + rhs_index * ldb];
            }

            b[row_index + rhs_index * ldb] = rhs_value / diag[row_index];
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void slalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, float *d, float *e, float *b,
                                      int *ldb, float *rcond, int *rank, float *work, int *iwork, int *info) {
    char job_all = 'A';
    int n_val;
    int nrhs_val;
    int ldb_val;
    int lwork;
    int solve_lwork;
    int svd_info;
    int solve_info;
    int solve_rank;
    float sigma_max;
    float cutoff;
    float effective_rcond;
    float tolerance_scale;
    float work_query[1] = {0.0F};
    float solve_query[1] = {0.0F};
    float *dense = NULL;
    float *dense_copy = NULL;
    float *b_copy = NULL;
    float *singular_values = NULL;
    float *u_matrix = NULL;
    float *vt_matrix = NULL;
    float *svd_work = NULL;
    float *solve_work = NULL;
    float *diag_original = NULL;
    float *offdiag_original = NULL;
    int *jpvt = NULL;

    (void)smlsiz;
    (void)work;
    (void)iwork;

    if (info == NULL || rank == NULL) {
        return;
    }

    *info = 0;
    n_val = *n;
    nrhs_val = *nrhs;
    ldb_val = *ldb;

    if (uplo == NULL || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (nrhs_val < 0) {
        *info = -4;
        return;
    }
    if (ldb_val < ((n_val > 0) ? n_val : 1)) {
        *info = -8;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) {
        *rank = 0;
        return;
    }

    dense = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    dense_copy = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    b_copy = (float *)calloc((size_t)ldb_val * (size_t)nrhs_val, sizeof(float));
    singular_values = (float *)calloc((size_t)n_val, sizeof(float));
    u_matrix = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    vt_matrix = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    diag_original = (float *)calloc((size_t)n_val, sizeof(float));
    offdiag_original = (float *)calloc((size_t)(n_val > 0 ? n_val - 1 : 0), sizeof(float));
    jpvt = (int *)calloc((size_t)n_val, sizeof(int));
    if (dense == NULL || dense_copy == NULL || b_copy == NULL || singular_values == NULL || u_matrix == NULL ||
        vt_matrix == NULL || diag_original == NULL || (n_val > 1 && offdiag_original == NULL) || jpvt == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(diag_original, d, (size_t)n_val * sizeof(float));
    if (n_val > 1) {
        memcpy(offdiag_original, e, (size_t)(n_val - 1) * sizeof(float));
    }

    slalsd_build_dense_matrix(*uplo, n_val, d, e, dense);
    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));

    lwork = -1;
    svd_info = 0;
    sgesvd_(&job_all, &job_all, &n_val, &n_val, dense_copy, &n_val, singular_values, u_matrix, &n_val, vt_matrix,
            &n_val, work_query, &lwork, &svd_info);
    if (svd_info != 0) {
        *info = svd_info;
        *rank = 0;
        goto cleanup;
    }

    lwork = slalsd_query_to_int(work_query[0]);
    svd_work = (float *)calloc((size_t)lwork, sizeof(float));
    if (svd_work == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    svd_info = 0;
    sgesvd_(&job_all, &job_all, &n_val, &n_val, dense_copy, &n_val, singular_values, u_matrix, &n_val, vt_matrix,
        &n_val, svd_work, &lwork, &svd_info);
    if (svd_info != 0) {
        *info = svd_info;
        *rank = 0;
        goto cleanup;
    }

    sigma_max = fabsf(singular_values[0]);
    tolerance_scale = (*rcond <= 0.0F || *rcond >= 1.0F) ? FLT_EPSILON : *rcond;
    cutoff = sigma_max * tolerance_scale;
    *rank = 0;
    for (int index = 0; index < n_val; ++index) {
        d[index] = fabsf(singular_values[index]);
        if (d[index] > cutoff) {
            (*rank)++;
        }
    }
    for (int index = 0; index + 1 < n_val; ++index) {
        e[index] = 0.0F;
    }

    if (*rank == n_val) {
        memcpy(b_copy, b, (size_t)ldb_val * (size_t)nrhs_val * sizeof(float));
        slalsd_full_rank_bidiagonal_solve(*uplo, n_val, nrhs_val, diag_original, offdiag_original, b_copy, ldb_val);

        for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
            for (int row_index = 0; row_index < n_val; ++row_index) {
                b[row_index + rhs_index * ldb_val] = b_copy[row_index + rhs_index * ldb_val];
            }
        }

        goto cleanup;
    }

    effective_rcond = (*rcond <= 0.0F || *rcond >= 1.0F) ? -1.0F : *rcond;
    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    memcpy(b_copy, b, (size_t)ldb_val * (size_t)nrhs_val * sizeof(float));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_lwork = -1;
    solve_rank = 0;
    solve_info = 0;
    sgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, b_copy, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_query, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    solve_lwork = slalsd_query_to_int(solve_query[0]);
    solve_work = (float *)calloc((size_t)solve_lwork, sizeof(float));
    if (solve_work == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    memcpy(b_copy, b, (size_t)ldb_val * (size_t)nrhs_val * sizeof(float));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_info = 0;
    sgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, b_copy, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
        for (int row_index = 0; row_index < n_val; ++row_index) {
            b[row_index + rhs_index * ldb_val] = b_copy[row_index + rhs_index * ldb_val];
        }
    }

cleanup:
    free(dense);
    free(dense_copy);
    free(b_copy);
    free(singular_values);
    free(u_matrix);
    free(vt_matrix);
    free(svd_work);
    free(solve_work);
    free(diag_original);
    free(offdiag_original);
    free(jpvt);
}
