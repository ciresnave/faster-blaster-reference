#ifndef GELSD_LABEL
#error GELSD_LABEL must be defined before including this template.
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

#ifndef GELSD_CALL
#error GELSD_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void gelsd_real_assert_vector_eq(const GELSD_TYPE *actual, const GELSD_TYPE *expected, int length,
                                       const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GELSD_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void gelsd_real_assert_singular_values(const GELSD_REAL_TYPE *actual, const GELSD_REAL_TYPE *expected,
                                             int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GELSD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void gelsd_real_build_structured_matrix(GELSD_TYPE *a, int n, int lda) {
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
                row_sum += fabs((double)a[(size_t)row + (size_t)col * (size_t)lda]);
            }
        }

        a[(size_t)row + (size_t)row * (size_t)lda] = GELSD_VALUE(row_sum + 8.0 + 0.0625 * (double)(row + 1), 0.0);
    }
}

static void gelsd_real_build_expected_solution(GELSD_TYPE *x, int n, int ldx, int nrhs) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[(size_t)row + (size_t)rhs * (size_t)ldx] =
                GELSD_VALUE(0.25 * (double)(rhs + 1) + 0.03125 * (double)(row + 1), 0.0);
        }
    }
}

static void gelsd_real_build_rhs(const GELSD_TYPE *a, int n, int lda,
                                const GELSD_TYPE *x, int ldx,
                                int nrhs, GELSD_TYPE *b, int ldb) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;

            for (int col = 0; col < n; ++col) {
                sum += (double)a[(size_t)row + (size_t)col * (size_t)lda] *
                       (double)x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            b[(size_t)row + (size_t)rhs * (size_t)ldb] = GELSD_VALUE(sum, 0.0);
        }
    }
}

static GELSD_REAL_TYPE gelsd_real_compute_residual(const GELSD_TYPE *a, int m, int n, int lda,
                                                  const GELSD_TYPE *b, int ldb,
                                                  const GELSD_TYPE *x, int ldx,
                                                  int nrhs) {
    double nr2 = 0.0;
    double nA2 = 0.0;
    double nx2 = 0.0;
    double nb2 = 0.0;

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < m; ++row) {
            double residual_entry = (double)b[(size_t)row + (size_t)rhs * (size_t)ldb];

            for (int col = 0; col < n; ++col) {
                residual_entry -= (double)a[(size_t)row + (size_t)col * (size_t)lda] *
                                  (double)x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            nr2 += residual_entry * residual_entry;
            nb2 += (double)b[(size_t)row + (size_t)rhs * (size_t)ldb] *
                   (double)b[(size_t)row + (size_t)rhs * (size_t)ldb];
        }

        for (int row = 0; row < n; ++row) {
            double value = (double)x[(size_t)row + (size_t)rhs * (size_t)ldx];
            nx2 += value * value;
        }
    }

    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            double value = (double)a[(size_t)row + (size_t)col * (size_t)lda];
            nA2 += value * value;
        }
    }

    double denom = sqrt(nA2) * sqrt(nx2) + sqrt(nb2);

    if (denom == 0.0) {
        return (GELSD_REAL_TYPE)0.0;
    }

    return (GELSD_REAL_TYPE)(sqrt(nr2) / denom);
}

static void test_gelsd_real_basic(void) {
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
        int iwork[1] = {7};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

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
        int iwork[1] = {6};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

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
        int lwork = 32;
        int info = 0;
        GELSD_TYPE a[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0)};
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[32];
        int iwork[32] = {0};

        for (int index = 0; index < 32; ++index) {
            work[index] = GELSD_VALUE(0.0, 0.0);
        }

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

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
        int lwork = 32;
        int info = 0;
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[32];
        int iwork[32] = {0};

        for (int index = 0; index < 32; ++index) {
            work[index] = GELSD_VALUE(0.0, 0.0);
        }

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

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
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        int iwork[32] = {0};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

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
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        int iwork[1] = {0};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " workspace query info");
        ASSERT_TRUE(GELSD_LWORK_FROM_QUERY(work[0]) > 0, GELSD_LABEL " workspace query lwork");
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
        GELSD_TYPE a[1] = {GELSD_VALUE(7.0, 0.0)};
        GELSD_TYPE b[1] = {GELSD_VALUE(9.0, 0.0)};
        GELSD_TYPE expected_b[1] = {GELSD_VALUE(9.0, 0.0)};
        GELSD_REAL_TYPE s[1] = {(GELSD_REAL_TYPE)11.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work[1] = {GELSD_VALUE(0.0, 0.0)};
        int iwork[1] = {5};

        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " zero-size info");
        gelsd_real_assert_vector_eq(b, expected_b, 1, GELSD_LABEL " zero-size b");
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
        GELSD_TYPE b_query[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_REAL_TYPE s_query[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE rcond = (GELSD_REAL_TYPE)-1.0;
        GELSD_TYPE work_query[1] = {GELSD_VALUE(0.0, 0.0)};
        int iwork_query[1] = {0};
        GELSD_TYPE a[4] = {
            GELSD_VALUE(2.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(0.0, 0.0), GELSD_VALUE(3.0, 0.0)
        };
        GELSD_TYPE b[2] = {GELSD_VALUE(2.0, 0.0), GELSD_VALUE(1.5, 0.0)};
        GELSD_TYPE expected_b[2] = {GELSD_VALUE(1.0, 0.0), GELSD_VALUE(0.5, 0.0)};
        GELSD_REAL_TYPE s[2] = {(GELSD_REAL_TYPE)0.0, (GELSD_REAL_TYPE)0.0};
        GELSD_REAL_TYPE expected_s[2] = {(GELSD_REAL_TYPE)3.0, (GELSD_REAL_TYPE)2.0};
        GELSD_TYPE *work = NULL;
        int *iwork = NULL;

        GELSD_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, work_query, &lwork,
                   iwork_query, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " exact solve query info");

        lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

        int liwork = iwork_query[0];
        if (liwork < 1) {
            liwork = 1;
        }
        iwork = (int *)calloc((size_t)liwork, sizeof(int));

        ASSERT_TRUE(work != NULL, GELSD_LABEL " exact solve work allocation");
        ASSERT_TRUE(iwork != NULL, GELSD_LABEL " exact solve iwork allocation");
        if (work == NULL || iwork == NULL) {
            free(work);
            free(iwork);
            return;
        }

        rank = -123;
        info = -123;
        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " exact solve info");
        ASSERT_EQ_INT(rank, 2, GELSD_LABEL " exact solve rank");
        gelsd_real_assert_vector_eq(b, expected_b, 2, GELSD_LABEL " exact solve b");
        gelsd_real_assert_singular_values(s, expected_s, 2, GELSD_LABEL " exact solve s");

        free(work);
        free(iwork);
    }

    TEST_CASE(GELSD_LABEL ": structured 16x16 multi-rhs exact solve preserves the known solution");
    {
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
        int iwork_query[1] = {0};
        GELSD_TYPE *work = NULL;
        int *iwork = NULL;

        ASSERT_TRUE(a_original != NULL, GELSD_LABEL " structured solve A allocation");
        ASSERT_TRUE(a_query != NULL, GELSD_LABEL " structured solve A query allocation");
        ASSERT_TRUE(a != NULL, GELSD_LABEL " structured solve A work allocation");
        ASSERT_TRUE(b_original != NULL, GELSD_LABEL " structured solve B allocation");
        ASSERT_TRUE(b_query != NULL, GELSD_LABEL " structured solve B query allocation");
        ASSERT_TRUE(b != NULL, GELSD_LABEL " structured solve B work allocation");
        ASSERT_TRUE(expected_x != NULL, GELSD_LABEL " structured solve X allocation");
        ASSERT_TRUE(s_query != NULL, GELSD_LABEL " structured solve singular query allocation");
        ASSERT_TRUE(s != NULL, GELSD_LABEL " structured solve singular allocation");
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

        gelsd_real_build_structured_matrix(a_original, n, lda);
        gelsd_real_build_expected_solution(expected_x, n, ldb, nrhs);
        gelsd_real_build_rhs(a_original, n, lda, expected_x, ldb, nrhs, b_original, ldb);
        memcpy(a_query, a_original, matrix_elems * sizeof(GELSD_TYPE));
        memcpy(a, a_original, matrix_elems * sizeof(GELSD_TYPE));
        memcpy(b_query, b_original, rhs_elems * sizeof(GELSD_TYPE));
        memcpy(b, b_original, rhs_elems * sizeof(GELSD_TYPE));

        GELSD_CALL(&m, &n, &nrhs, a_query, &lda, b_query, &ldb, s_query, &rcond, &rank, work_query, &lwork,
                   iwork_query, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " structured solve query info");

        lwork = GELSD_LWORK_FROM_QUERY(work_query[0]);
        if (lwork < 1) {
            lwork = 1;
        }
        work = (GELSD_TYPE *)calloc((size_t)lwork, sizeof(GELSD_TYPE));

        int liwork = iwork_query[0];
        if (liwork < 1) {
            liwork = 1;
        }
        iwork = (int *)calloc((size_t)liwork, sizeof(int));

        ASSERT_TRUE(work != NULL, GELSD_LABEL " structured solve work allocation");
        ASSERT_TRUE(iwork != NULL, GELSD_LABEL " structured solve iwork allocation");
        if (work == NULL || iwork == NULL) {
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
            free(iwork);
            return;
        }

        rank = -123;
        info = -123;
        GELSD_CALL(&m, &n, &nrhs, a, &lda, b, &ldb, s, &rcond, &rank, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(info, 0, GELSD_LABEL " structured solve info");
        ASSERT_EQ_INT(rank, 16, GELSD_LABEL " structured solve rank");
        gelsd_real_assert_vector_eq(b, expected_x, (int)rhs_elems, GELSD_LABEL " structured solve x");
        GELSD_ASSERT_REAL_EQ(gelsd_real_compute_residual(a_original, m, n, lda, b_original, ldb, b, ldb, nrhs),
                             (GELSD_REAL_TYPE)0.0, GELSD_LABEL " structured solve residual");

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
        free(iwork);
    }
}

int main(void) {
    srand(42);
    test_gelsd_real_basic();
    print_test_summary(GELSD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}