#include <blas_reference.h>
#include <lapack_forward_decls.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    float r;
    float i;
} clalsd_complex_t;

static void clalsd_build_dense_matrix(char uplo, int n, const float *d, const float *e, float *dense) {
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

static int clalsd_query_to_int(float query_value) {
    int size = (int)ceilf(query_value);
    return (size > 0) ? size : 1;
}

static void clalsd_extract_component(const clalsd_complex_t *b, int n_val, int nrhs_val, int ldb_val, int imaginary,
                                     float *component) {
    for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
        for (int row_index = 0; row_index < n_val; ++row_index) {
            const clalsd_complex_t value = b[row_index + rhs_index * ldb_val];

            component[row_index + rhs_index * ldb_val] = imaginary ? value.i : value.r;
        }
    }
}

static void clalsd_store_component(clalsd_complex_t *b, int n_val, int nrhs_val, int ldb_val, int imaginary,
                                   const float *component) {
    for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
        for (int row_index = 0; row_index < n_val; ++row_index) {
            clalsd_complex_t *value = &b[row_index + rhs_index * ldb_val];

            if (imaginary) {
                value->i = component[row_index + rhs_index * ldb_val];
            } else {
                value->r = component[row_index + rhs_index * ldb_val];
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void clalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, float *d, float *e,
                                      clalsd_complex_t *b, int *ldb, float *rcond, int *rank, clalsd_complex_t *work,
                                      float *rwork, int *iwork, int *info) {
    char job_all = 'A';
    int n_val;
    int nrhs_val;
    int ldb_val;
    int lwork;
    int solve_lwork;
    int svd_info;
    float work_query[1] = {0.0F};
    float solve_query[1] = {0.0F};
    float *dense = NULL;
    float *dense_copy = NULL;
    float *rhs_real = NULL;
    float *rhs_imag = NULL;
    float *singular_values = NULL;
    float *u_matrix = NULL;
    float *vt_matrix = NULL;
    float *svd_work = NULL;
    float *solve_work = NULL;
    int *jpvt = NULL;
    int solve_info;
    int solve_rank;
    float sigma_max;
    float cutoff;
    float effective_rcond;
    float tolerance_scale;

    (void)smlsiz;
    (void)work;
    (void)rwork;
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
    rhs_real = (float *)calloc((size_t)ldb_val * (size_t)nrhs_val, sizeof(float));
    rhs_imag = (float *)calloc((size_t)ldb_val * (size_t)nrhs_val, sizeof(float));
    singular_values = (float *)calloc((size_t)n_val, sizeof(float));
    u_matrix = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    vt_matrix = (float *)calloc((size_t)n_val * (size_t)n_val, sizeof(float));
    jpvt = (int *)calloc((size_t)n_val, sizeof(int));
    if (dense == NULL || dense_copy == NULL || rhs_real == NULL || rhs_imag == NULL || singular_values == NULL ||
        u_matrix == NULL || vt_matrix == NULL || jpvt == NULL || b == NULL || d == NULL || e == NULL ||
        rcond == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    clalsd_build_dense_matrix(*uplo, n_val, d, e, dense);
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

    lwork = clalsd_query_to_int(work_query[0]);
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

    clalsd_extract_component(b, n_val, nrhs_val, ldb_val, 0, rhs_real);
    clalsd_extract_component(b, n_val, nrhs_val, ldb_val, 1, rhs_imag);

    effective_rcond = (*rcond <= 0.0F || *rcond >= 1.0F) ? -1.0F : *rcond;
    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_lwork = -1;
    solve_rank = 0;
    solve_info = 0;
    sgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_real, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_query, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    solve_lwork = clalsd_query_to_int(solve_query[0]);
    solve_work = (float *)calloc((size_t)solve_lwork, sizeof(float));
    if (solve_work == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_info = 0;
    sgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_real, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(float));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_info = 0;
    sgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_imag, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    clalsd_store_component(b, n_val, nrhs_val, ldb_val, 0, rhs_real);
    clalsd_store_component(b, n_val, nrhs_val, ldb_val, 1, rhs_imag);

cleanup:
    free(dense);
    free(dense_copy);
    free(rhs_real);
    free(rhs_imag);
    free(singular_values);
    free(u_matrix);
    free(vt_matrix);
    free(svd_work);
    free(solve_work);
    free(jpvt);
}
