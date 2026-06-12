#ifndef GELSD_LABEL
#error GELSD_LABEL must be defined before including this template.
#endif

#ifndef GELSD_OP_ID
#error GELSD_OP_ID must be defined before including this template.
#endif

#ifndef GELSD_DTYPE_ID
#error GELSD_DTYPE_ID must be defined before including this template.
#endif

#ifndef GELSD_TYPE
#error GELSD_TYPE must be defined before including this template.
#endif

#ifndef GELSD_REAL_TYPE
#error GELSD_REAL_TYPE must be defined before including this template.
#endif

#ifndef GELSD_VALUE
#error GELSD_VALUE must be defined before including this template.
#endif

#ifndef GELSD_ASSERT_EQ
#error GELSD_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GELSD_ASSERT_REAL_EQ
#error GELSD_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef GELSD_LWORK_FROM_QUERY
#error GELSD_LWORK_FROM_QUERY must be defined before including this template.
#endif

#ifndef GELSD_RWORK_FROM_QUERY
#error GELSD_RWORK_FROM_QUERY must be defined before including this template.
#endif

#ifndef GELSD_CALL
#error GELSD_CALL must be defined before including this template.
#endif

#ifndef GELSD_SVD_CALL
#error GELSD_SVD_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static double gelsd_complex_abs2(GELSD_TYPE value) {
    double real_part = (double)__real__ value;
    double imag_part = (double)__imag__ value;

    return real_part * real_part + imag_part * imag_part;
}

static void gelsd_complex_assert_vector_eq(const GELSD_TYPE *actual, const GELSD_TYPE *expected, int length,
                                          const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GELSD_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void gelsd_complex_assert_singular_values(const GELSD_REAL_TYPE *actual, const GELSD_REAL_TYPE *expected,
                                                int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GELSD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void gelsd_complex_compute_expected_singular_values(const GELSD_TYPE *a, int n, int lda,
                                                          GELSD_REAL_TYPE *expected_s, const char *case_prefix) {
    int lwork = -1;
    int info = -123;
    int ldu = 1;
    int ldvt = 1;
    char job_none = 'N';
    size_t matrix_elems = (size_t)lda * (size_t)n;
    GELSD_TYPE work_query[1] = {GELSD_VALUE(0.0, 0.0)};
    GELSD_REAL_TYPE rwork_dummy[1] = {(GELSD_REAL_TYPE)0.0};
    GELSD_TYPE u_dummy[1] = {GELSD_VALUE(0.0, 0.0)};
    GELSD_TYPE vt_dummy[1] = {GELSD_VALUE(0.0, 0.0)};
    GELSD_TYPE *a_svd = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *work = NULL;
    char label[160];

    snprintf(label, sizeof(label), "%s singular reference allocation", case_prefix);
    ASSERT_TRUE(a_svd != NULL, label);
    if (a_svd == NULL) {
        return;
    }

    memcpy(a_svd, a, matrix_elems * sizeof(GELSD_TYPE));
    GELSD_SVD_CALL(&job_none, &job_none, &n, &n, a_svd, &lda, expected_s, u_dummy, &ldu, vt_dummy, &ldvt, work_query,
                   &lwork, rwork_dummy, &info);

    snprintf(label, sizeof(label), "%s singular reference query info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);

    lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
    if (lwork < 1) {
        lwork = 1;
    }
    work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

    snprintf(label, sizeof(label), "%s singular reference work allocation", case_prefix);
    ASSERT_TRUE(work != NULL, label);
    if (work == NULL) {
        free(a_svd);
        return;
    }

    memcpy(a_svd, a, matrix_elems * sizeof(GELSD_TYPE));
    info = -123;
    GELSD_SVD_CALL(&job_none, &job_none, &n, &n, a_svd, &lda, expected_s, u_dummy, &ldu, vt_dummy, &ldvt, work,
                   &lwork, rwork_dummy, &info);

    snprintf(label, sizeof(label), "%s singular reference info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);

    free(a_svd);
    free(work);
}

static void gelsd_complex_build_structured_matrix(GELSD_TYPE *a, int n, int lda) {
    memset(a, 0, (size_t)lda * (size_t)n * sizeof(*a));

    for (int row = 0; row < n; ++row) {
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col == row) {
                continue;
            }

            double scale = 0.125 / (double)abs(col - row);

            a[(size_t)row + (size_t)col * (size_t)lda] = GELSD_VALUE((col > row) ? -scale : scale, 0.0);
        }
    }

    for (int row = 0; row < n; ++row) {
        double row_sum = 0.0;
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col != row) {
                row_sum += sqrt(gelsd_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]));
            }
        }

        a[(size_t)row + (size_t)row * (size_t)lda] = GELSD_VALUE(row_sum + 8.0 + 0.0625 * (double)(row + 1), 0.0);
    }
}

static void gelsd_complex_build_expected_solution(GELSD_TYPE *x, int n, int ldx, int nrhs) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[(size_t)row + (size_t)rhs * (size_t)ldx] =
                GELSD_VALUE(0.25 * (double)(rhs + 1) + 0.03125 * (double)(row + 1), 0.0);
        }
    }
}

static void gelsd_complex_build_rhs(const GELSD_TYPE *a, int n, int lda,
                                   const GELSD_TYPE *x, int ldx,
                                   int nrhs, GELSD_TYPE *b, int ldb) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            GELSD_TYPE sum = GELSD_VALUE(0.0, 0.0);

            for (int col = 0; col < n; ++col) {
                sum += a[(size_t)row + (size_t)col * (size_t)lda] * x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            b[(size_t)row + (size_t)rhs * (size_t)ldb] = sum;
        }
    }
}

static GELSD_REAL_TYPE gelsd_complex_compute_residual(const GELSD_TYPE *a, int m, int n, int lda,
                                                     const GELSD_TYPE *b, int ldb,
                                                     const GELSD_TYPE *x, int ldx,
                                                     int nrhs) {
    double nr2 = 0.0;
    double nA2 = 0.0;
    double nx2 = 0.0;
    double nb2 = 0.0;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            GELSD_TYPE residual_entry = b[(size_t)row + (size_t)rhs * (size_t)ldb];

            for (int col = 0; col < n; ++col) {
                residual_entry -= a[(size_t)row + (size_t)col * (size_t)lda] * x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            nr2 += gelsd_complex_abs2(residual_entry);
            nb2 += gelsd_complex_abs2(b[(size_t)row + (size_t)rhs * (size_t)ldb]);
        }

        for (int row = 0; row < n; ++row) {
            nx2 += gelsd_complex_abs2(x[(size_t)row + (size_t)rhs * (size_t)ldx]);
        }
    }

    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            nA2 += gelsd_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]);
        }
    }

    double denom = sqrt(nA2) * sqrt(nx2) + sqrt(nb2);

    if (denom == 0.0) {
        return (GELSD_REAL_TYPE)0.0;
    }

    return (GELSD_REAL_TYPE)(sqrt(nr2) / denom);
}

static double gelsd_complex_residual_threshold(void) {
    return (sizeof(GELSD_REAL_TYPE) == sizeof(float)) ? 5.0e-5 : 1.0e-11;
}

typedef struct {
    uint32_t state;
} gelsd_lcg_t;

static void gelsd_lcg_seed(gelsd_lcg_t *rng, uint32_t seed) {
    rng->state = seed | 1u;
}

static uint32_t gelsd_lcg_next(gelsd_lcg_t *rng) {
    rng->state = rng->state * 1664525u + 1013904223u;
    return rng->state;
}

static double gelsd_lcg_normal(gelsd_lcg_t *rng, double mean, double stddev) {
    double u1 = ((double)(gelsd_lcg_next(rng) + 1u)) / ((double)0x100000000ULL);
    double u2 = ((double)(gelsd_lcg_next(rng))) / ((double)0xffffffffu);
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * 3.14159265358979323846 * u2);

    return mean + stddev * z;
}

static uint32_t gelsd_complex_judge_normal_seed(int case_index) {
    return ((uint32_t)GELSD_OP_ID * 2654435761u) ^
           ((uint32_t)GELSD_DTYPE_ID * 40503u) ^
           ((uint32_t)1u * 7u) ^
           ((uint32_t)case_index * 1234567u);
}

static void gelsd_complex_fill_judge_random_case(GELSD_TYPE *a, size_t a_count,
                                                 GELSD_TYPE *b, size_t b_count,
                                                 uint32_t seed, double scale) {
    gelsd_lcg_t rng;

    gelsd_lcg_seed(&rng, seed);
    for (size_t index = 0; index < a_count; ++index) {
        a[index] = GELSD_VALUE(gelsd_lcg_normal(&rng, 0.0, scale), gelsd_lcg_normal(&rng, 0.0, scale));
    }
    for (size_t index = 0; index < b_count; ++index) {
        b[index] = GELSD_VALUE(gelsd_lcg_normal(&rng, 0.0, scale), gelsd_lcg_normal(&rng, 0.0, scale));
    }
}

static void gelsd_complex_run_structured_solve_case(int dimension, int nrhs, int verify_solution,
                                                    const char *case_prefix) {
    int m = dimension;
    int n = dimension;
    int lda = dimension;
    int ldb = dimension;
    int rank = -123;
    int lwork = -1;
    int info = -123;
    size_t matrix_elems = (size_t)lda * (size_t)n;
    size_t rhs_elems = (size_t)ldb * (size_t)nrhs;
    GELSD_TYPE *a_original = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *a_query = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *a = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b_original = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b_query = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *expected_x = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_REAL_TYPE *s_query = (GELSD_REAL_TYPE *)calloc((size_t)n, sizeof(GELSD_REAL_TYPE));
    GELSD_REAL_TYPE *s = (GELSD_REAL_TYPE *)calloc((size_t)n, sizeof(GELSD_REAL_TYPE));
    GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
    GELSD_TYPE work_query[1] = {GELSD_VALUE(0.0, 0.0)};
    GELSD_REAL_TYPE rwork_query[1] = {(GELSD_REAL_TYPE)0.0};
    int iwork_query[1] = {0};
    GELSD_TYPE *work = NULL;
    GELSD_REAL_TYPE *rwork = NULL;
    int *iwork = NULL;
    char label[128];

    snprintf(label, sizeof(label), "%s A allocation", case_prefix);
    ASSERT_TRUE(a_original != NULL, label);
    snprintf(label, sizeof(label), "%s A query allocation", case_prefix);
    ASSERT_TRUE(a_query != NULL, label);
    snprintf(label, sizeof(label), "%s A work allocation", case_prefix);
    ASSERT_TRUE(a != NULL, label);
    snprintf(label, sizeof(label), "%s B allocation", case_prefix);
    ASSERT_TRUE(b_original != NULL, label);
    snprintf(label, sizeof(label), "%s B query allocation", case_prefix);
    ASSERT_TRUE(b_query != NULL, label);
    snprintf(label, sizeof(label), "%s B work allocation", case_prefix);
    ASSERT_TRUE(b != NULL, label);
    snprintf(label, sizeof(label), "%s X allocation", case_prefix);
    ASSERT_TRUE(expected_x != NULL, label);
    snprintf(label, sizeof(label), "%s singular query allocation", case_prefix);
    ASSERT_TRUE(s_query != NULL, label);
    snprintf(label, sizeof(label), "%s singular allocation", case_prefix);
    ASSERT_TRUE(s != NULL, label);
    if (a_original == NULL || a_query == NULL || a == NULL || b_original == NULL || b_query == NULL || b == NULL ||
        expected_x == NULL || s_query == NULL || s == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(expected_x);
        free(s_query);
        free(s);
        return;
    }

    gelsd_complex_build_structured_matrix(a_original, n, lda);
    gelsd_complex_build_expected_solution(expected_x, n, ldb, nrhs);
    gelsd_complex_build_rhs(a_original, n, lda, expected_x, ldb, nrhs, b_original, ldb);
    memcpy(a_query, a_original, matrix_elems * sizeof(GELSD_TYPE));
    memcpy(a, a_original, matrix_elems * sizeof(GELSD_TYPE));
    memcpy(b_query, b_original, rhs_elems * sizeof(GELSD_TYPE));
    memcpy(b, b_original, rhs_elems * sizeof(GELSD_TYPE));

    GELSD_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, work_query, &lwork,
               rwork_query, iwork_query, &info);

    snprintf(label, sizeof(label), "%s query info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);

    lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
    if (lwork < 1) {
        lwork = 1;
    }
    work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

    int lrwork = GELSD_RWORK_FROM_QUERY(rwork_query[0]);
    if (lrwork < 1) {
        lrwork = 1;
    }
    rwork = (GELSD_REAL_TYPE *)calloc((size_t)lrwork, sizeof(GELSD_REAL_TYPE));

    int liwork = iwork_query[0];
    if (liwork < 1) {
        liwork = 1;
    }
    iwork = (int *)calloc((size_t)liwork, sizeof(int));

    snprintf(label, sizeof(label), "%s work allocation", case_prefix);
    ASSERT_TRUE(work != NULL, label);
    snprintf(label, sizeof(label), "%s rwork allocation", case_prefix);
    ASSERT_TRUE(rwork != NULL, label);
    snprintf(label, sizeof(label), "%s iwork allocation", case_prefix);
    ASSERT_TRUE(iwork != NULL, label);
    if (work == NULL || rwork == NULL || iwork == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(expected_x);
        free(s_query);
        free(s);
        free(work);
        free(rwork);
        free(iwork);
        return;
    }

    rank = -123;
    info = -123;
    GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

    snprintf(label, sizeof(label), "%s info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);
    snprintf(label, sizeof(label), "%s rank", case_prefix);
    ASSERT_EQ_INT(rank, n, label);
    if (verify_solution) {
        GELSD_REAL_TYPE *expected_s = (GELSD_REAL_TYPE *)calloc((size_t)n, sizeof(GELSD_REAL_TYPE));
        char singular_label[160];

        gelsd_complex_assert_vector_eq(b, expected_x, (int)rhs_elems, case_prefix);
        snprintf(label, sizeof(label), "%s singular reference allocation", case_prefix);
        ASSERT_TRUE(expected_s != NULL, label);
        if (expected_s != NULL) {
            gelsd_complex_compute_expected_singular_values(a_original, n, lda, expected_s, case_prefix);
            snprintf(singular_label, sizeof(singular_label), "%s singular values", case_prefix);
            gelsd_complex_assert_singular_values(s, expected_s, n, singular_label);
        }
        free(expected_s);
    }

    double residual = (double)gelsd_complex_compute_residual(a_original, m, n, lda, b_original, ldb, b, ldb, nrhs);

    snprintf(label, sizeof(label), "%s residual", case_prefix);
    ASSERT_TRUE(residual <= gelsd_complex_residual_threshold(), label);

    free(a_original);
    free(a_query);
    free(a);
    free(b_original);
    free(b_query);
    free(b);
    free(expected_x);
    free(s_query);
    free(s);
    free(work);
    free(rwork);
    free(iwork);
}

static void gelsd_complex_run_judge_normal_case(int case_index) {
    int m = 128;
    int n = 128;
    int nrhs = 128;
    int lda = 128;
    int ldb = 128;
    int rank = -123;
    int lwork = -1;
    int info = -123;
    size_t matrix_elems = (size_t)lda * (size_t)n;
    size_t rhs_elems = (size_t)ldb * (size_t)nrhs;
    uint32_t seed = gelsd_complex_judge_normal_seed(case_index);
    GELSD_TYPE *a_original = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *a_query = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *a = (GELSD_TYPE *)calloc(matrix_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b_original = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b_query = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_TYPE *b = (GELSD_TYPE *)calloc(rhs_elems, sizeof(GELSD_TYPE));
    GELSD_REAL_TYPE *s_query = (GELSD_REAL_TYPE *)calloc((size_t)n, sizeof(GELSD_REAL_TYPE));
    GELSD_REAL_TYPE *s = (GELSD_REAL_TYPE *)calloc((size_t)n, sizeof(GELSD_REAL_TYPE));
    GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
    GELSD_TYPE work_query[1] = {GELSD_VALUE(0.0, 0.0)};
    GELSD_REAL_TYPE rwork_query[1] = {(GELSD_REAL_TYPE)0.0};
    int iwork_query[1] = {0};
    GELSD_TYPE *work = NULL;
    GELSD_REAL_TYPE *rwork = NULL;
    int *iwork = NULL;
    char case_prefix[128];
    char label[160];

    snprintf(case_prefix, sizeof(case_prefix), "%s judge normal case %d", GELSD_LABEL, case_index);

    snprintf(label, sizeof(label), "%s A allocation", case_prefix);
    ASSERT_TRUE(a_original != NULL, label);
    snprintf(label, sizeof(label), "%s A query allocation", case_prefix);
    ASSERT_TRUE(a_query != NULL, label);
    snprintf(label, sizeof(label), "%s A work allocation", case_prefix);
    ASSERT_TRUE(a != NULL, label);
    snprintf(label, sizeof(label), "%s B allocation", case_prefix);
    ASSERT_TRUE(b_original != NULL, label);
    snprintf(label, sizeof(label), "%s B query allocation", case_prefix);
    ASSERT_TRUE(b_query != NULL, label);
    snprintf(label, sizeof(label), "%s B work allocation", case_prefix);
    ASSERT_TRUE(b != NULL, label);
    snprintf(label, sizeof(label), "%s singular query allocation", case_prefix);
    ASSERT_TRUE(s_query != NULL, label);
    snprintf(label, sizeof(label), "%s singular allocation", case_prefix);
    ASSERT_TRUE(s != NULL, label);
    if (a_original == NULL || a_query == NULL || a == NULL || b_original == NULL || b_query == NULL || b == NULL ||
        s_query == NULL || s == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(s_query);
        free(s);
        return;
    }

    gelsd_complex_fill_judge_random_case(a_original, matrix_elems, b_original, rhs_elems, seed, 1.0);
    memcpy(a_query, a_original, matrix_elems * sizeof(GELSD_TYPE));
    memcpy(a, a_original, matrix_elems * sizeof(GELSD_TYPE));
    memcpy(b_query, b_original, rhs_elems * sizeof(GELSD_TYPE));
    memcpy(b, b_original, rhs_elems * sizeof(GELSD_TYPE));

    GELSD_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, work_query, &lwork,
               rwork_query, iwork_query, &info);

    snprintf(label, sizeof(label), "%s query info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);

    lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
    if (lwork < 1) {
        lwork = 1;
    }
    work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

    int lrwork = GELSD_RWORK_FROM_QUERY(rwork_query[0]);
    if (lrwork < 1) {
        lrwork = 1;
    }
    rwork = (GELSD_REAL_TYPE *)calloc((size_t)lrwork, sizeof(GELSD_REAL_TYPE));

    int liwork = iwork_query[0];
    if (liwork < 1) {
        liwork = 1;
    }
    iwork = (int *)calloc((size_t)liwork, sizeof(int));

    snprintf(label, sizeof(label), "%s work allocation", case_prefix);
    ASSERT_TRUE(work != NULL, label);
    snprintf(label, sizeof(label), "%s rwork allocation", case_prefix);
    ASSERT_TRUE(rwork != NULL, label);
    snprintf(label, sizeof(label), "%s iwork allocation", case_prefix);
    ASSERT_TRUE(iwork != NULL, label);
    if (work == NULL || rwork == NULL || iwork == NULL) {
        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(s_query);
        free(s);
        free(work);
        free(rwork);
        free(iwork);
        return;
    }

    rank = -123;
    info = -123;
    GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

    snprintf(label, sizeof(label), "%s info", case_prefix);
    ASSERT_EQ_INT(info, 0, label);
    snprintf(label, sizeof(label), "%s rank", case_prefix);
    ASSERT_EQ_INT(rank, n, label);

    double residual = (double)gelsd_complex_compute_residual(a_original, m, n, lda, b_original, ldb, b, ldb, nrhs);
    double threshold = (sizeof(GELSD_REAL_TYPE) == sizeof(float)) ? 1.0e-4 : 1.0e-10;

    snprintf(label, sizeof(label), "%s residual %.6e <= %.6e", case_prefix, residual, threshold);
    ASSERT_TRUE(residual <= threshold, label);

    free(a_original);
    free(a_query);
    free(a);
    free(b_original);
    free(b_query);
    free(b);
    free(s_query);
    free(s);
    free(work);
    free(rwork);
    free(iwork);
}

static void test_gelsd_complex_basic(void) {
    TEST_SUITE(GELSD_LABEL " basic");

    TEST_CASE(GELSD_LABEL ": negative m is rejected");
    {
        int m = -1;
        int n = 0;
        int nrhs = 0;
        int lda = 1;
        int ldb = 1;
        int rank = -99;
        int lwork = 1;
        int info = 0;
        GELSD_TYPE a[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_TYPE b[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE s[1] = {(GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork[1] = {(GELSD_REAL_TYPE)0.0};
        int iwork[1] = {7};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -1, GELSD_LABEL " negative m info");
        ASSERT_EQ_INT(rank, -99, GELSD_LABEL " negative m rank preserved");
    }

    TEST_CASE(GELSD_LABEL ": negative n is rejected");
    {
        int m = 0;
        int n = -1;
        int nrhs = 0;
        int lda = 1;
        int ldb = 1;
        int rank = -98;
        int lwork = 1;
        int info = 0;
        GELSD_TYPE a[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_TYPE b[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE s[1] = {(GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork[1] = {(GELSD_REAL_TYPE)0.0};
        int iwork[1] = {6};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -2, GELSD_LABEL " negative n info");
        ASSERT_EQ_INT(rank, -98, GELSD_LABEL " negative n rank preserved");
    }

    TEST_CASE(GELSD_LABEL ": short lda is rejected");
    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int rank = -97;
        int lwork = 64;
        int info = 0;
        GELSD_TYPE a[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0)};
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[64];
        GELSD_REAL_TYPE rwork[64];
        int iwork[64] = {0};

        for (int index = 0; index < 64; ++index) {
            work[index] = GELSD_VALUE(0.0, 0.0);
            rwork[index] = (GELSD_REAL_TYPE)0.0;
        }

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -5, GELSD_LABEL " short lda info");
        ASSERT_EQ_INT(rank, -97, GELSD_LABEL " short lda rank preserved");
    }

    TEST_CASE(GELSD_LABEL ": short ldb is rejected");
    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int rank = -96;
        int lwork = 64;
        int info = 0;
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[64];
        GELSD_REAL_TYPE rwork[64];
        int iwork[64] = {0};

        for (int index = 0; index < 64; ++index) {
            work[index] = GELSD_VALUE(0.0, 0.0);
            rwork[index] = (GELSD_REAL_TYPE)0.0;
        }

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -7, GELSD_LABEL " short ldb info");
        ASSERT_EQ_INT(rank, -96, GELSD_LABEL " short ldb rank preserved");
    }

    TEST_CASE(GELSD_LABEL ": short lwork is rejected");
    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int rank = -95;
        int lwork = 1;
        int info = 0;
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork[64] = {(GELSD_REAL_TYPE)0.0};
        int iwork[64] = {0};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, -12, GELSD_LABEL " short lwork info");
        ASSERT_EQ_INT(rank, -95, GELSD_LABEL " short lwork rank preserved");
    }

    TEST_CASE(GELSD_LABEL ": workspace query reports positive sizes");
    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int rank = -123;
        int lwork = -1;
        int info = -123;
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork[1] = {(GELSD_REAL_TYPE)0.0};
        int iwork[1] = {0};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " workspace query info");
        ASSERT_TRUE(GELSD_LWORK_FROM_QUERY(work[0]) > 0, GELSD_LABEL " workspace query lwork");
        ASSERT_TRUE(GELSD_RWORK_FROM_QUERY(rwork[0]) > 0, GELSD_LABEL " workspace query lrwork");
        ASSERT_TRUE(iwork[0] > 0, GELSD_LABEL " workspace query liwork");
    }

    TEST_CASE(GELSD_LABEL ": zero-size quick return preserves B");
    {
        int m = 0;
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int rank = -94;
        int lwork = 1;
        int info = -123;
        GELSD_TYPE a[1] = {GELSD_VALUE(7.0, -2.0)};
        GELSD_TYPE b[1] = {GELSD_VALUE(9.0, 1.0)};
        GELSD_TYPE expected_b[1] = {GELSD_VALUE(9.0, 1.0)};
        GELSD_REAL_TYPE s[1] = {(GELSD_REAL_TYPE)11.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork[1] = {(GELSD_REAL_TYPE)0.0};
        int iwork[1] = {5};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " zero-size info");
        gelsd_complex_assert_vector_eq(b, expected_b, 1, GELSD_LABEL " zero-size b");
    }

    TEST_CASE(GELSD_LABEL ": exact 2x2 solve reports rank and singular values");
    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int rank = -123;
        int lwork = -1;
        int info = -123;
        GELSD_TYPE a_query[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b_query[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_REAL_TYPE s_query[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work_query[1] = {GELSD_VALUE(0.0, 0.0)};
        GELSD_REAL_TYPE rwork_query[1] = {(GELSD_REAL_TYPE)0.0};
        int iwork_query[1] = {0};
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 4.0), GELSD_VALUE(1.5, -1.5)};
        GELSD_TYPE expected_b[2] = {GELSD_VALUE(1.0, 2.0), GELSD_VALUE(0.5, -0.5)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE expected_s[2] = {(GELSD_REAL_TYPE)3.0, (GELSD_REAL_TYPE)2.0};
        GELSD_TYPE *work = NULL;
        GELSD_REAL_TYPE *rwork = NULL;
        int *iwork = NULL;

        GELSD_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, work_query, &lwork,
                   rwork_query, iwork_query, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " exact solve query info");

        lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

        int lrwork = GELSD_RWORK_FROM_QUERY(rwork_query[0]);
        if (lrwork < 1) {
            lrwork = 1;
        }
        rwork = (GELSD_REAL_TYPE *)calloc((size_t)lrwork, sizeof(GELSD_REAL_TYPE));

        int liwork = iwork_query[0];
        if (liwork < 1) {
            liwork = 1;
        }
        iwork = (int *)calloc((size_t)liwork, sizeof(int));

        ASSERT_TRUE(work != NULL, GELSD_LABEL " exact solve work allocation");
        ASSERT_TRUE(rwork != NULL, GELSD_LABEL " exact solve rwork allocation");
        ASSERT_TRUE(iwork != NULL, GELSD_LABEL " exact solve iwork allocation");
        if (work == NULL || rwork == NULL || iwork == NULL) {
            free(work);
            free(rwork);
            free(iwork);
            return;
        }

        rank = -123;
        info = -123;
        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " exact solve info");
        ASSERT_EQ_INT(rank, 2, GELSD_LABEL " exact solve rank");
        gelsd_complex_assert_vector_eq(b, expected_b, 2, GELSD_LABEL " exact solve b");
        gelsd_complex_assert_singular_values(s, expected_s, 2, GELSD_LABEL " exact solve s");

        free(work);
        free(rwork);
        free(iwork);
    }

    TEST_CASE(GELSD_LABEL ": structured 16x16 multi-rhs exact solve preserves the known solution");
    {
        gelsd_complex_run_structured_solve_case(16, 16, 1, GELSD_LABEL " structured 16x16 solve");
    }

    TEST_CASE(GELSD_LABEL ": structured 128x128 multi-rhs exact solve preserves a small residual");
    {
        gelsd_complex_run_structured_solve_case(128, 128, 0, GELSD_LABEL " structured 128x128 solve");
    }

    TEST_CASE(GELSD_LABEL ": judge small normal corpus cases preserve a small residual");
    {
        for (int case_index = 0; case_index < 8; ++case_index) {
            gelsd_complex_run_judge_normal_case(case_index);
        }
    }

}

int main(void) {
    srand(42);
    test_gelsd_complex_basic();
    print_test_summary(GELSD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}