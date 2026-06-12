#include "../test_common.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double gelss_complex_abs2(GELSS_TYPE value) {
    double real_part = (double)__real__ value;
    double imag_part = (double)__imag__ value;

    return real_part * real_part + imag_part * imag_part;
}

static GELSS_REAL_TYPE gelss_complex_value_tolerance(void) {
    return (sizeof(GELSS_REAL_TYPE) == sizeof(float)) ? (GELSS_REAL_TYPE)2.0e-4F : (GELSS_REAL_TYPE)1.0e-11;
}

static GELSS_REAL_TYPE gelss_complex_residual_tolerance(void) {
    return (sizeof(GELSS_REAL_TYPE) == sizeof(float)) ? (GELSS_REAL_TYPE)2.0e-5F : (GELSS_REAL_TYPE)1.0e-12;
}

static void gelss_complex_assert_vector_eq(const GELSS_TYPE *actual, const GELSS_TYPE *expected, int length) {
    GELSS_REAL_TYPE tolerance = gelss_complex_value_tolerance();

    for (int index = 0; index < length; ++index) {
        GELSS_ASSERT_VALUE_EQ(actual[index], expected[index], tolerance);
    }
}

static void gelss_complex_build_structured_matrix(GELSS_TYPE *a, int n, int lda) {
    memset(a, 0, (size_t)lda * (size_t)n * sizeof(*a));

    for (int row = 0; row < n; ++row) {
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col == row) {
                continue;
            }

            double scale = 0.125 / (double)abs(col - row);

            a[(size_t)row + (size_t)col * (size_t)lda] = GELSS_VALUE((col > row) ? -scale : scale, 0.0);
        }
    }

    for (int row = 0; row < n; ++row) {
        double row_sum = 0.0;
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col != row) {
                row_sum += sqrt(gelss_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]));
            }
        }

        a[(size_t)row + (size_t)row * (size_t)lda] = GELSS_VALUE(row_sum + 8.0 + 0.0625 * (double)(row + 1), 0.0);
    }
}

static void gelss_complex_build_expected_solution(GELSS_TYPE *x, int n, int ldx, int nrhs) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[(size_t)row + (size_t)rhs * (size_t)ldx] =
                GELSS_VALUE(0.25 * (double)(rhs + 1) + 0.03125 * (double)(row + 1), 0.0);
        }
    }
}

static void gelss_complex_build_rhs(const GELSS_TYPE *a, int n, int lda, const GELSS_TYPE *x, int ldx, int nrhs,
                                    GELSS_TYPE *b, int ldb) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            GELSS_TYPE sum = GELSS_VALUE(0.0, 0.0);

            for (int col = 0; col < n; ++col) {
                sum += a[(size_t)row + (size_t)col * (size_t)lda] * x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            b[(size_t)row + (size_t)rhs * (size_t)ldb] = sum;
        }
    }
}

static GELSS_REAL_TYPE gelss_complex_compute_residual(const GELSS_TYPE *a, int m, int n, int lda,
                                                      const GELSS_TYPE *b, int ldb, const GELSS_TYPE *x, int ldx,
                                                      int nrhs) {
    double nr2 = 0.0;
    double nA2 = 0.0;
    double nx2 = 0.0;
    double nb2 = 0.0;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            GELSS_TYPE residual_entry = b[(size_t)row + (size_t)rhs * (size_t)ldb];

            for (int col = 0; col < n; ++col) {
                residual_entry -= a[(size_t)row + (size_t)col * (size_t)lda] * x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            nr2 += gelss_complex_abs2(residual_entry);
            nb2 += gelss_complex_abs2(b[(size_t)row + (size_t)rhs * (size_t)ldb]);
        }

        for (int row = 0; row < n; ++row) {
            nx2 += gelss_complex_abs2(x[(size_t)row + (size_t)rhs * (size_t)ldx]);
        }
    }

    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            nA2 += gelss_complex_abs2(a[(size_t)row + (size_t)col * (size_t)lda]);
        }
    }

    double denom = sqrt(nA2) * sqrt(nx2) + sqrt(nb2);

    if (denom == 0.0) {
        return (GELSS_REAL_TYPE)0.0;
    }

    return (GELSS_REAL_TYPE)(sqrt(nr2) / denom);
}

#ifndef GELSS_LABEL
#error "GELSS_LABEL must be defined before including gelss_complex_test_template.h"
#endif

#ifndef GELSS_TYPE
#error "GELSS_TYPE must be defined before including gelss_complex_test_template.h"
#endif

#ifndef GELSS_REAL_TYPE
#error "GELSS_REAL_TYPE must be defined before including gelss_complex_test_template.h"
#endif

#ifndef GELSS_CALL
#error "GELSS_CALL must be defined before including gelss_complex_test_template.h"
#endif

#ifndef GELSS_ASSERT_REAL_EQ
#error "GELSS_ASSERT_REAL_EQ must be defined before including gelss_complex_test_template.h"
#endif

#ifndef GELSS_ASSERT_VALUE_EQ
#error "GELSS_ASSERT_VALUE_EQ must be defined before including gelss_complex_test_template.h"
#endif

static void GELSS_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int rank = -1;
    int lwork = 16;
    int info = 0;
    GELSS_TYPE a[1] = {0};
    GELSS_TYPE b[1] = {0};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[16] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": negative m is rejected");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -1, GELSS_LABEL " should reject negative m with info=-1");
}

static void GELSS_TEST_INVALID_N(void) {
    int m = 1;
    int n = -1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int rank = -1;
    int lwork = 16;
    int info = 0;
    GELSS_TYPE a[1] = {0};
    GELSS_TYPE b[1] = {0};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[16] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": negative n is rejected");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -2, GELSS_LABEL " should reject negative n with info=-2");
}

static void GELSS_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 2;
    int rank = -1;
    int lwork = 16;
    int info = 0;
    GELSS_TYPE a[2] = {0};
    GELSS_TYPE b[2] = {0};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[16] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": short lda is rejected");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -5, GELSS_LABEL " should reject short lda with info=-5");
}

static void GELSS_TEST_INVALID_LDB(void) {
    int m = 1;
    int n = 2;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int rank = -1;
    int lwork = 16;
    int info = 0;
    GELSS_TYPE a[2] = {0};
    GELSS_TYPE b[2] = {0};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[16] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": short ldb is rejected");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -7, GELSS_LABEL " should reject short ldb with info=-7");
}

static void GELSS_TEST_INVALID_LWORK(void) {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int rank = -1;
    int lwork = 0;
    int info = 0;
    GELSS_TYPE a[1] = {0};
    GELSS_TYPE b[1] = {0};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[1] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": short lwork is rejected");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -12, GELSS_LABEL " should reject short lwork with info=-12");
}

static void GELSS_TEST_WORKSPACE_QUERY(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int rank = -1;
    int lwork = -1;
    int info = 0;
    GELSS_TYPE a[4] = {0};
    GELSS_TYPE b[2] = {0};
    GELSS_REAL_TYPE s[2] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE query_work[1] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": workspace query reports positive sizes");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, query_work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSS_LABEL " workspace query should succeed");
    ASSERT_TRUE(GELSS_QUERY_VALUE(query_work) > (GELSS_REAL_TYPE)0, "workspace query should return a positive size");
}

static void GELSS_TEST_ZERO_SIZE(void) {
    int m = 0;
    int n = 0;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int rank = -1;
    int lwork = 1;
    int info = 0;
    GELSS_TYPE a[1] = {0};
    GELSS_TYPE b[1] = {GELSS_VALUE(7.0, 0.0)};
    GELSS_REAL_TYPE s[1] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[1] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": zero-size quick return preserves B");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSS_LABEL " zero-size case should succeed");
    ASSERT_EQ_INT(rank, 0, GELSS_LABEL " zero-size case should set rank=0");
    GELSS_ASSERT_VALUE_EQ(b[0], GELSS_VALUE(7.0, 0.0), 1e-6);
}

static void GELSS_TEST_EXACT_SOLVE(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int rank = -1;
    int lwork = 64;
    int info = 0;
    GELSS_TYPE a[4] = {
        GELSS_VALUE(2.0, 0.0), GELSS_VALUE(0.0, 0.0),
        GELSS_VALUE(0.0, 0.0), GELSS_VALUE(3.0, 0.0)
    };
    GELSS_TYPE b[2] = {GELSS_VALUE(2.0, 0.0), GELSS_VALUE(1.5, 0.0)};
    GELSS_REAL_TYPE s[2] = {0};
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE work[64] = {0};
    GELSS_REAL_TYPE rwork[16] = {0};

    TEST_CASE(GELSS_LABEL ": exact 2x2 solve reports rank and singular values");
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GELSS_LABEL " exact solve should succeed");
    ASSERT_EQ_INT(rank, 2, GELSS_LABEL " exact solve should report rank=2");
    GELSS_ASSERT_REAL_EQ(s[0], (GELSS_REAL_TYPE)3.0, 1e-4);
    GELSS_ASSERT_REAL_EQ(s[1], (GELSS_REAL_TYPE)2.0, 1e-4);
    GELSS_ASSERT_VALUE_EQ(b[0], GELSS_VALUE(1.0, 0.0), 1e-4);
    GELSS_ASSERT_VALUE_EQ(b[1], GELSS_VALUE(0.5, 0.0), 1e-4);
}

static void GELSS_TEST_STRUCTURED_MULTI_RHS_EXACT_SOLVE(void) {
    int m = 16;
    int n = 16;
    int nrhs = 16;
    int lda = 16;
    int ldb = 16;
    int rank = -123;
    int lwork = -1;
    int info = -123;
    size_t matrix_elems = (size_t)lda * (size_t)n;
    size_t rhs_elems = (size_t)ldb * (size_t)nrhs;
    GELSS_TYPE *a_original = (GELSS_TYPE *)calloc(matrix_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *a_query = (GELSS_TYPE *)calloc(matrix_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *a = (GELSS_TYPE *)calloc(matrix_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *b_original = (GELSS_TYPE *)calloc(rhs_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *b_query = (GELSS_TYPE *)calloc(rhs_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *b = (GELSS_TYPE *)calloc(rhs_elems, sizeof(GELSS_TYPE));
    GELSS_TYPE *expected_x = (GELSS_TYPE *)calloc(rhs_elems, sizeof(GELSS_TYPE));
    GELSS_REAL_TYPE *s_query = (GELSS_REAL_TYPE *)calloc((size_t)n, sizeof(GELSS_REAL_TYPE));
    GELSS_REAL_TYPE *s = (GELSS_REAL_TYPE *)calloc((size_t)n, sizeof(GELSS_REAL_TYPE));
    GELSS_REAL_TYPE rcond = (GELSS_REAL_TYPE)-1;
    GELSS_TYPE query_work[1] = {GELSS_VALUE(0.0, 0.0)};
    GELSS_REAL_TYPE rwork_query[1] = {(GELSS_REAL_TYPE)0.0};
    GELSS_TYPE *work = NULL;
    GELSS_REAL_TYPE *rwork = NULL;

    TEST_CASE(GELSS_LABEL ": structured 16x16 multi-rhs exact solve preserves the known solution");
    ASSERT_TRUE(a_original != NULL, GELSS_LABEL " structured solve A allocation");
    ASSERT_TRUE(a_query != NULL, GELSS_LABEL " structured solve A query allocation");
    ASSERT_TRUE(a != NULL, GELSS_LABEL " structured solve A work allocation");
    ASSERT_TRUE(b_original != NULL, GELSS_LABEL " structured solve B allocation");
    ASSERT_TRUE(b_query != NULL, GELSS_LABEL " structured solve B query allocation");
    ASSERT_TRUE(b != NULL, GELSS_LABEL " structured solve B work allocation");
    ASSERT_TRUE(expected_x != NULL, GELSS_LABEL " structured solve X allocation");
    ASSERT_TRUE(s_query != NULL, GELSS_LABEL " structured solve singular query allocation");
    ASSERT_TRUE(s != NULL, GELSS_LABEL " structured solve singular allocation");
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

    gelss_complex_build_structured_matrix(a_original, n, lda);
    gelss_complex_build_expected_solution(expected_x, n, ldb, nrhs);
    gelss_complex_build_rhs(a_original, n, lda, expected_x, ldb, nrhs, b_original, ldb);
    memcpy(a_query, a_original, matrix_elems * sizeof(GELSS_TYPE));
    memcpy(a, a_original, matrix_elems * sizeof(GELSS_TYPE));
    memcpy(b_query, b_original, rhs_elems * sizeof(GELSS_TYPE));
    memcpy(b, b_original, rhs_elems * sizeof(GELSS_TYPE));

    GELSS_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, query_work, &lwork, rwork_query,
               &info);

    ASSERT_EQ_INT(info, 0, GELSS_LABEL " structured solve query info");

    lwork = (int)GELSS_QUERY_VALUE(query_work);
    if (lwork < 1) {
        lwork = 1;
    }
    work = (GELSS_TYPE *)calloc((size_t)lwork, sizeof(GELSS_TYPE));

    int lrwork = (int)rwork_query[0];
    if (lrwork < 1) {
        lrwork = 1;
    }
    rwork = (GELSS_REAL_TYPE *)calloc((size_t)lrwork, sizeof(GELSS_REAL_TYPE));

    ASSERT_TRUE(work != NULL, GELSS_LABEL " structured solve work allocation");
    ASSERT_TRUE(rwork != NULL, GELSS_LABEL " structured solve rwork allocation");
    if (work == NULL || rwork == NULL) {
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
        return;
    }

    rank = -123;
    info = -123;
    GELSS_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, rwork, &info);

    ASSERT_EQ_INT(info, 0, GELSS_LABEL " structured solve info");
    ASSERT_EQ_INT(rank, 16, GELSS_LABEL " structured solve rank");
    gelss_complex_assert_vector_eq(b, expected_x, (int)rhs_elems);
    GELSS_ASSERT_REAL_EQ(gelss_complex_compute_residual(a_original, m, n, lda, b_original, ldb, b, ldb, nrhs),
                         (GELSS_REAL_TYPE)0.0, gelss_complex_residual_tolerance());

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
}

static void GELSS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(GELSS_LABEL " basic");
    GELSS_TEST_INVALID_M();
    GELSS_TEST_INVALID_N();
    GELSS_TEST_INVALID_LDA();
    GELSS_TEST_INVALID_LDB();
    GELSS_TEST_INVALID_LWORK();
    GELSS_TEST_WORKSPACE_QUERY();
    GELSS_TEST_ZERO_SIZE();
    GELSS_TEST_EXACT_SOLVE();
    GELSS_TEST_STRUCTURED_MULTI_RHS_EXACT_SOLVE();
}
