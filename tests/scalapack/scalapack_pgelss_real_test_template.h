#ifndef SCALAPACK_PGELSS_REAL_FN
#error SCALAPACK_PGELSS_REAL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSS_REAL_DIRECT_FN
#error SCALAPACK_PGELSS_REAL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSS_REAL_LABEL
#error SCALAPACK_PGELSS_REAL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSS_REAL_TYPE
#error SCALAPACK_PGELSS_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSS_REAL_VALUE
#error SCALAPACK_PGELSS_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSS_REAL_ASSERT_EQ
#error SCALAPACK_PGELSS_REAL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static SCALAPACK_PGELSS_REAL_TYPE pgelss_real_residual_tolerance(void) {
    return (sizeof(SCALAPACK_PGELSS_REAL_TYPE) == sizeof(float)) ? (SCALAPACK_PGELSS_REAL_TYPE)1.0e-5F
                                                                  : (SCALAPACK_PGELSS_REAL_TYPE)1.0e-12;
}

static void pgelss_real_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgelss_real_assert_array_eq(const SCALAPACK_PGELSS_REAL_TYPE *actual,
                                        const SCALAPACK_PGELSS_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGELSS_REAL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pgelss_real_build_structured_matrix(SCALAPACK_PGELSS_REAL_TYPE *a, int n, int lda) {
    memset(a, 0, (size_t)lda * (size_t)n * sizeof(*a));

    for (int row = 0; row < n; ++row) {
        int col_begin = (row > 0) ? (row - 1) : 0;
        int col_end = (row + 1 < n) ? (row + 1) : (n - 1);

        for (int col = col_begin; col <= col_end; ++col) {
            if (col == row) {
                continue;
            }

            double scale = 0.125 / (double)abs(col - row);

            a[(size_t)row + (size_t)col * (size_t)lda] = SCALAPACK_PGELSS_REAL_VALUE((col > row) ? -scale : scale);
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

        a[(size_t)row + (size_t)row * (size_t)lda] = SCALAPACK_PGELSS_REAL_VALUE(row_sum + 8.0 + 0.0625 * (double)(row + 1));
    }
}

static void pgelss_real_build_expected_solution(SCALAPACK_PGELSS_REAL_TYPE *x, int n, int ldx, int nrhs) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[(size_t)row + (size_t)rhs * (size_t)ldx] =
                SCALAPACK_PGELSS_REAL_VALUE(0.25 * (double)(rhs + 1) + 0.03125 * (double)(row + 1));
        }
    }
}

static void pgelss_real_build_rhs(const SCALAPACK_PGELSS_REAL_TYPE *a,
                                  int n,
                                  int lda,
                                  const SCALAPACK_PGELSS_REAL_TYPE *x,
                                  int ldx,
                                  int nrhs,
                                  SCALAPACK_PGELSS_REAL_TYPE *b,
                                  int ldb) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;

            for (int col = 0; col < n; ++col) {
                sum += (double)a[(size_t)row + (size_t)col * (size_t)lda] *
                       (double)x[(size_t)col + (size_t)rhs * (size_t)ldx];
            }

            b[(size_t)row + (size_t)rhs * (size_t)ldb] = SCALAPACK_PGELSS_REAL_VALUE(sum);
        }
    }
}

static SCALAPACK_PGELSS_REAL_TYPE pgelss_real_compute_residual(const SCALAPACK_PGELSS_REAL_TYPE *a,
                                                               int m,
                                                               int n,
                                                               int lda,
                                                               const SCALAPACK_PGELSS_REAL_TYPE *b,
                                                               int ldb,
                                                               const SCALAPACK_PGELSS_REAL_TYPE *x,
                                                               int ldx,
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
        return (SCALAPACK_PGELSS_REAL_TYPE)0.0;
    }

    return (SCALAPACK_PGELSS_REAL_TYPE)(sqrt(nr2) / denom);
}

static void test_invalid_m_sets_info_minus_one(void) {
    TEST_SUITE(SCALAPACK_PGELSS_REAL_LABEL " basic");
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": negative m is rejected");

    {
        int m = -1;
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int rank = -1;
        int lwork = 16;
        int info = 123;
        SCALAPACK_PGELSS_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE s[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE work[16] = {0.0};

        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work,
                                 &lwork, &info);

        ASSERT_EQ_INT(info, -1, SCALAPACK_PGELSS_REAL_LABEL " invalid m info");
    }
}

static void test_invalid_n_sets_info_minus_two(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": negative n is rejected");

    {
        int m = 1;
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int rank = -1;
        int lwork = 16;
        int info = 123;
        SCALAPACK_PGELSS_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE s[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE work[16] = {0.0};

        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work,
                                 &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PGELSS_REAL_LABEL " invalid n info");
    }
}

static void test_invalid_lwork_sets_info_minus_twelve(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": short lwork is rejected");

    {
        int m = 1;
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int rank = -1;
        int lwork = 0;
        int info = 123;
        SCALAPACK_PGELSS_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE s[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE work[1] = {0.0};

        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work,
                                 &lwork, &info);

        ASSERT_EQ_INT(info, -12, SCALAPACK_PGELSS_REAL_LABEL " invalid lwork info");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": workspace query matches direct call");

    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9];
        int descb[9];
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = -1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSS_REAL_TYPE direct_a[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_a[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE direct_b[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_b[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE direct_s[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_s[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE direct_work[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_work[1] = {0.0};

        pgelss_real_fill_desc(desca, 100);
        pgelss_real_fill_desc(descb, 200);

        SCALAPACK_PGELSS_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_s, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_s, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSS_REAL_LABEL " workspace info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSS_REAL_LABEL " workspace rank");
        pgelss_real_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGELSS_REAL_LABEL " workspace a");
        pgelss_real_assert_array_eq(wrapper_b, direct_b, 2, SCALAPACK_PGELSS_REAL_LABEL " workspace b");
        pgelss_real_assert_array_eq(wrapper_s, direct_s, 2, SCALAPACK_PGELSS_REAL_LABEL " workspace s");
        pgelss_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGELSS_REAL_LABEL " workspace work");
    }
}

static void test_zero_size_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": zero-size quick return matches direct call");

    {
        int m = 0;
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9];
        int descb[9];
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSS_REAL_TYPE direct_a[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_a[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE direct_b[1] = {SCALAPACK_PGELSS_REAL_VALUE(7.0)};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_b[1] = {SCALAPACK_PGELSS_REAL_VALUE(7.0)};
        SCALAPACK_PGELSS_REAL_TYPE direct_s[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_s[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE direct_work[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_work[1] = {0.0};

        pgelss_real_fill_desc(desca, 300);
        pgelss_real_fill_desc(descb, 400);

        SCALAPACK_PGELSS_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_s, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_s, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSS_REAL_LABEL " zero-size info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSS_REAL_LABEL " zero-size rank");
        pgelss_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGELSS_REAL_LABEL " zero-size a");
        pgelss_real_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGELSS_REAL_LABEL " zero-size b");
        pgelss_real_assert_array_eq(wrapper_s, direct_s, 1, SCALAPACK_PGELSS_REAL_LABEL " zero-size s");
        pgelss_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGELSS_REAL_LABEL " zero-size work");
    }
}

static void test_exact_solve_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": exact 2x2 solve matches direct call");

    {
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9];
        int descb[9];
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = 64;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSS_REAL_TYPE direct_a[4] = {
            SCALAPACK_PGELSS_REAL_VALUE(2.0), SCALAPACK_PGELSS_REAL_VALUE(0.0),
            SCALAPACK_PGELSS_REAL_VALUE(0.0), SCALAPACK_PGELSS_REAL_VALUE(3.0)
        };
        SCALAPACK_PGELSS_REAL_TYPE wrapper_a[4];
        SCALAPACK_PGELSS_REAL_TYPE direct_b[2] = {SCALAPACK_PGELSS_REAL_VALUE(2.0), SCALAPACK_PGELSS_REAL_VALUE(1.5)};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_b[2];
        SCALAPACK_PGELSS_REAL_TYPE direct_s[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_s[2] = {0.0, 0.0};
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE direct_work[64] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE wrapper_work[64] = {0.0};

        pgelss_real_fill_desc(desca, 500);
        pgelss_real_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGELSS_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_s, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_s, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSS_REAL_LABEL " exact solve info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSS_REAL_LABEL " exact solve rank");
        pgelss_real_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGELSS_REAL_LABEL " exact solve a");
        pgelss_real_assert_array_eq(wrapper_b, direct_b, 2, SCALAPACK_PGELSS_REAL_LABEL " exact solve b");
        pgelss_real_assert_array_eq(wrapper_s, direct_s, 2, SCALAPACK_PGELSS_REAL_LABEL " exact solve s");
    }
}

static void test_structured_multi_rhs_preserves_known_solution(void) {
    TEST_CASE(SCALAPACK_PGELSS_REAL_LABEL ": structured 16x16 multi-rhs exact solve preserves the known solution");

    {
        int m = 16;
        int n = 16;
        int nrhs = 16;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9];
        int descb[9];
        int rank = -1;
        int lwork = -1;
        int info = 123;
        size_t matrix_elems = (size_t)m * (size_t)n;
        size_t rhs_elems = (size_t)n * (size_t)nrhs;
        SCALAPACK_PGELSS_REAL_TYPE *a_original =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(matrix_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *a_query =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(matrix_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *a =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(matrix_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *b_original =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(rhs_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *b_query =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(rhs_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *b =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(rhs_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *expected_x =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc(rhs_elems, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE *s =
            (SCALAPACK_PGELSS_REAL_TYPE *)calloc((size_t)n, sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        SCALAPACK_PGELSS_REAL_TYPE rcond = -1.0;
        SCALAPACK_PGELSS_REAL_TYPE query_work[1] = {0.0};
        SCALAPACK_PGELSS_REAL_TYPE *work = NULL;

        pgelss_real_fill_desc(desca, 700);
        pgelss_real_fill_desc(descb, 800);

        ASSERT_TRUE(a_original != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve A allocation");
        ASSERT_TRUE(a_query != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve A query allocation");
        ASSERT_TRUE(a != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve A work allocation");
        ASSERT_TRUE(b_original != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve B allocation");
        ASSERT_TRUE(b_query != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve B query allocation");
        ASSERT_TRUE(b != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve B work allocation");
        ASSERT_TRUE(expected_x != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve X allocation");
        ASSERT_TRUE(s != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve singular allocation");
        if (a_original == NULL || a_query == NULL || a == NULL || b_original == NULL || b_query == NULL || b == NULL ||
            expected_x == NULL || s == NULL) {
            free(a_original);
            free(a_query);
            free(a);
            free(b_original);
            free(b_query);
            free(b);
            free(expected_x);
            free(s);
            return;
        }

        pgelss_real_build_structured_matrix(a_original, n, m);
        pgelss_real_build_expected_solution(expected_x, n, n, nrhs);
        pgelss_real_build_rhs(a_original, n, m, expected_x, n, nrhs, b_original, n);
        memcpy(a_query, a_original, matrix_elems * sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        memcpy(a, a_original, matrix_elems * sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        memcpy(b_query, b_original, rhs_elems * sizeof(SCALAPACK_PGELSS_REAL_TYPE));
        memcpy(b, b_original, rhs_elems * sizeof(SCALAPACK_PGELSS_REAL_TYPE));

        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, a_query, &ia, &ja, desca, b_query, &ib, &jb, descb, s, &rcond,
                                 &rank, query_work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PGELSS_REAL_LABEL " structured solve query info");

        lwork = (int)query_work[0];
        if (lwork < 1) {
            lwork = 4096;
        }
        work = (SCALAPACK_PGELSS_REAL_TYPE *)calloc((size_t)lwork, sizeof(SCALAPACK_PGELSS_REAL_TYPE));

        ASSERT_TRUE(work != NULL, SCALAPACK_PGELSS_REAL_LABEL " structured solve work allocation");
        if (work == NULL) {
            free(a_original);
            free(a_query);
            free(a);
            free(b_original);
            free(b_query);
            free(b);
            free(expected_x);
            free(s);
            return;
        }

        rank = -1;
        info = 123;
        SCALAPACK_PGELSS_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, s, &rcond, &rank, work,
                                 &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PGELSS_REAL_LABEL " structured solve info");
        ASSERT_EQ_INT(rank, 16, SCALAPACK_PGELSS_REAL_LABEL " structured solve rank");
        pgelss_real_assert_array_eq(b, expected_x, (int)rhs_elems, SCALAPACK_PGELSS_REAL_LABEL " structured solve x");
        ASSERT_TRUE(pgelss_real_compute_residual(a_original, m, n, m, b_original, n, b, n, nrhs) <=
                        pgelss_real_residual_tolerance(),
                    SCALAPACK_PGELSS_REAL_LABEL " structured solve residual");

        free(a_original);
        free(a_query);
        free(a);
        free(b_original);
        free(b_query);
        free(b);
        free(expected_x);
        free(s);
        free(work);
    }
}

int main(void) {
    reset_test_stats();
    test_invalid_m_sets_info_minus_one();
    test_invalid_n_sets_info_minus_two();
    test_invalid_lwork_sets_info_minus_twelve();
    test_workspace_query_matches_direct();
    test_zero_size_quick_return_matches_direct();
    test_exact_solve_matches_direct();
    test_structured_multi_rhs_preserves_known_solution();
    print_test_summary(SCALAPACK_PGELSS_REAL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}