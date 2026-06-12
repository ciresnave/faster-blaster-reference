#include <blas_reference.h>
#include <lapack_forward_decls.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double r;
    double i;
} zlalsd_complex_t;

static void zlalsd_build_dense_matrix(char uplo, int n, const double *d, const double *e, double *dense) {
    memset(dense, 0, (size_t)n * (size_t)n * sizeof(double));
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

static int zlalsd_query_to_int(double query_value) {
    int size = (int)ceil(query_value);
    return (size > 0) ? size : 1;
}

static void zlalsd_full_rank_bidiagonal_solve(char uplo, int n, int nrhs, const double *diag, const double *offdiag,
                                              zlalsd_complex_t *b, int ldb) {
    if (uplo == 'U' || uplo == 'u') {
        for (int rhs_index = 0; rhs_index < nrhs; ++rhs_index) {
            for (int row_index = n - 1; row_index >= 0; --row_index) {
                zlalsd_complex_t rhs_value = b[row_index + rhs_index * ldb];

                if (row_index + 1 < n) {
                    const double scale = offdiag[row_index];
                    const zlalsd_complex_t next_value = b[row_index + 1 + rhs_index * ldb];

                    rhs_value.r -= scale * next_value.r;
                    rhs_value.i -= scale * next_value.i;
                }

                rhs_value.r /= diag[row_index];
                rhs_value.i /= diag[row_index];
                b[row_index + rhs_index * ldb] = rhs_value;
            }
        }
        return;
    }

    for (int rhs_index = 0; rhs_index < nrhs; ++rhs_index) {
        for (int row_index = 0; row_index < n; ++row_index) {
            zlalsd_complex_t rhs_value = b[row_index + rhs_index * ldb];

            if (row_index > 0) {
                const double scale = offdiag[row_index - 1];
                const zlalsd_complex_t prev_value = b[row_index - 1 + rhs_index * ldb];

                rhs_value.r -= scale * prev_value.r;
                rhs_value.i -= scale * prev_value.i;
            }

            rhs_value.r /= diag[row_index];
            rhs_value.i /= diag[row_index];
            b[row_index + rhs_index * ldb] = rhs_value;
        }
    }
}

static void zlalsd_extract_component(const zlalsd_complex_t *b, int n_val, int nrhs_val, int ldb_val, int imaginary,
                                     double *component) {
    for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
        for (int row_index = 0; row_index < n_val; ++row_index) {
            const zlalsd_complex_t value = b[row_index + rhs_index * ldb_val];

            component[row_index + rhs_index * ldb_val] = imaginary ? value.i : value.r;
        }
    }
}

static void zlalsd_store_component(zlalsd_complex_t *b, int n_val, int nrhs_val, int ldb_val, int imaginary,
                                   const double *component) {
    for (int rhs_index = 0; rhs_index < nrhs_val; ++rhs_index) {
        for (int row_index = 0; row_index < n_val; ++row_index) {
            zlalsd_complex_t *value = &b[row_index + rhs_index * ldb_val];

            if (imaginary) {
                value->i = component[row_index + rhs_index * ldb_val];
            } else {
                value->r = component[row_index + rhs_index * ldb_val];
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zlalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, double *d, double *e,
                                      zlalsd_complex_t *b, int *ldb, double *rcond, int *rank, zlalsd_complex_t *work,
                                      double *rwork, int *iwork, int *info) {
    char job_all = 'A';
    int n_val;
    int nrhs_val;
    int ldb_val;
    int lwork;
    int solve_lwork;
    int svd_info;
    double work_query[1] = {0.0};
    double solve_query[1] = {0.0};
    double *dense = NULL;
    double *dense_copy = NULL;
    double *rhs_real = NULL;
    double *rhs_imag = NULL;
    double *singular_values = NULL;
    double *u_matrix = NULL;
    double *vt_matrix = NULL;
    double *svd_work = NULL;
    double *solve_work = NULL;
    double *diag_original = NULL;
    double *offdiag_original = NULL;
    int *jpvt = NULL;
    int solve_info;
    int solve_rank;
    double sigma_max;
    double cutoff;
    double effective_rcond;
    double tolerance_scale;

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

    dense = (double *)calloc((size_t)n_val * (size_t)n_val, sizeof(double));
    dense_copy = (double *)calloc((size_t)n_val * (size_t)n_val, sizeof(double));
    rhs_real = (double *)calloc((size_t)ldb_val * (size_t)nrhs_val, sizeof(double));
    rhs_imag = (double *)calloc((size_t)ldb_val * (size_t)nrhs_val, sizeof(double));
    singular_values = (double *)calloc((size_t)n_val, sizeof(double));
    u_matrix = (double *)calloc((size_t)n_val * (size_t)n_val, sizeof(double));
    vt_matrix = (double *)calloc((size_t)n_val * (size_t)n_val, sizeof(double));
    diag_original = (double *)calloc((size_t)n_val, sizeof(double));
    offdiag_original = (double *)calloc((size_t)(n_val > 0 ? n_val - 1 : 0), sizeof(double));
    jpvt = (int *)calloc((size_t)n_val, sizeof(int));
    if (dense == NULL || dense_copy == NULL || rhs_real == NULL || rhs_imag == NULL || singular_values == NULL ||
        u_matrix == NULL || vt_matrix == NULL || diag_original == NULL || (n_val > 1 && offdiag_original == NULL) ||
        jpvt == NULL || b == NULL || d == NULL || e == NULL || rcond == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(diag_original, d, (size_t)n_val * sizeof(double));
    if (n_val > 1) {
        memcpy(offdiag_original, e, (size_t)(n_val - 1) * sizeof(double));
    }

    zlalsd_build_dense_matrix(*uplo, n_val, d, e, dense);
    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(double));

    lwork = -1;
    svd_info = 0;
    dgesvd_(&job_all, &job_all, &n_val, &n_val, dense_copy, &n_val, singular_values, u_matrix, &n_val, vt_matrix,
            &n_val, work_query, &lwork, &svd_info);
    if (svd_info != 0) {
        *info = svd_info;
        *rank = 0;
        goto cleanup;
    }

    lwork = zlalsd_query_to_int(work_query[0]);
    svd_work = (double *)calloc((size_t)lwork, sizeof(double));
    if (svd_work == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(double));
    svd_info = 0;
    dgesvd_(&job_all, &job_all, &n_val, &n_val, dense_copy, &n_val, singular_values, u_matrix, &n_val, vt_matrix,
            &n_val, svd_work, &lwork, &svd_info);
    if (svd_info != 0) {
        *info = svd_info;
        *rank = 0;
        goto cleanup;
    }

    sigma_max = fabs(singular_values[0]);
    tolerance_scale = (*rcond <= 0.0 || *rcond >= 1.0) ? DBL_EPSILON : *rcond;
    cutoff = sigma_max * tolerance_scale;
    *rank = 0;
    for (int index = 0; index < n_val; ++index) {
        d[index] = fabs(singular_values[index]);
        if (d[index] > cutoff) {
            (*rank)++;
        }
    }
    for (int index = 0; index + 1 < n_val; ++index) {
        e[index] = 0.0;
    }

    if (*rank == n_val) {
        zlalsd_full_rank_bidiagonal_solve(*uplo, n_val, nrhs_val, diag_original, offdiag_original, b, ldb_val);
        goto cleanup;
    }

    zlalsd_extract_component(b, n_val, nrhs_val, ldb_val, 0, rhs_real);
    zlalsd_extract_component(b, n_val, nrhs_val, ldb_val, 1, rhs_imag);

    effective_rcond = (*rcond <= 0.0 || *rcond >= 1.0) ? -1.0 : *rcond;
    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(double));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_lwork = -1;
    solve_rank = 0;
    solve_info = 0;
    dgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_real, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_query, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    solve_lwork = zlalsd_query_to_int(solve_query[0]);
    solve_work = (double *)calloc((size_t)solve_lwork, sizeof(double));
    if (solve_work == NULL) {
        *info = -100;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(double));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_info = 0;
    dgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_real, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    memcpy(dense_copy, dense, (size_t)n_val * (size_t)n_val * sizeof(double));
    memset(jpvt, 0, (size_t)n_val * sizeof(int));
    solve_info = 0;
    dgelsy_(&n_val, &n_val, &nrhs_val, dense_copy, &n_val, rhs_imag, &ldb_val, jpvt, &effective_rcond, &solve_rank,
            solve_work, &solve_lwork, &solve_info);
    if (solve_info != 0) {
        *info = solve_info;
        *rank = 0;
        goto cleanup;
    }

    zlalsd_store_component(b, n_val, nrhs_val, ldb_val, 0, rhs_real);
    zlalsd_store_component(b, n_val, nrhs_val, ldb_val, 1, rhs_imag);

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
    free(diag_original);
    free(offdiag_original);
    free(jpvt);
}
