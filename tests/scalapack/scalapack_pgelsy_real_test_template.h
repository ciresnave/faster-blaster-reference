#ifndef SCALAPACK_PGELSY_REAL_FN
#error SCALAPACK_PGELSY_REAL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSY_REAL_DIRECT_FN
#error SCALAPACK_PGELSY_REAL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSY_REAL_LABEL
#error SCALAPACK_PGELSY_REAL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSY_REAL_TYPE
#error SCALAPACK_PGELSY_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSY_REAL_VALUE
#error SCALAPACK_PGELSY_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELSY_REAL_ASSERT_EQ
#error SCALAPACK_PGELSY_REAL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pgelsy_real_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgelsy_real_assert_array_eq(const SCALAPACK_PGELSY_REAL_TYPE *actual,
                                        const SCALAPACK_PGELSY_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGELSY_REAL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pgelsy_real_assert_int_array_eq(const int *actual,
                                            const int *expected,
                                            int count,
                                            const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_invalid_m_sets_info_minus_one(void) {
    TEST_SUITE(SCALAPACK_PGELSY_REAL_LABEL " basic");
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": negative m is rejected");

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
        int jpvt[1] = {0};
        int rank = -1;
        int lwork = 16;
        int info = 123;
        SCALAPACK_PGELSY_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE work[16] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank,
                                 work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, SCALAPACK_PGELSY_REAL_LABEL " invalid m info");
    }
}

static void test_invalid_n_sets_info_minus_two(void) {
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": negative n is rejected");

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
        int jpvt[1] = {0};
        int rank = -1;
        int lwork = 16;
        int info = 123;
        SCALAPACK_PGELSY_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE work[16] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank,
                                 work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PGELSY_REAL_LABEL " invalid n info");
    }
}

static void test_invalid_lwork_sets_info_minus_twelve(void) {
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": short lwork is rejected");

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
        int jpvt[1] = {0};
        int rank = -1;
        int lwork = 0;
        int info = 123;
        SCALAPACK_PGELSY_REAL_TYPE a[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE b[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE work[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank,
                                 work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, SCALAPACK_PGELSY_REAL_LABEL " invalid lwork info");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": workspace query matches direct call");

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
        int direct_jpvt[2] = {0, 0};
        int wrapper_jpvt[2] = {0, 0};
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = -1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSY_REAL_TYPE direct_a[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_a[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGELSY_REAL_TYPE direct_b[2] = {0.0, 0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_b[2] = {0.0, 0.0};
        SCALAPACK_PGELSY_REAL_TYPE direct_work[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_work[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        pgelsy_real_fill_desc(desca, 100);
        pgelsy_real_fill_desc(descb, 200);

        SCALAPACK_PGELSY_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_jpvt, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_jpvt, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSY_REAL_LABEL " workspace info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSY_REAL_LABEL " workspace rank");
        pgelsy_real_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGELSY_REAL_LABEL " workspace a");
        pgelsy_real_assert_array_eq(wrapper_b, direct_b, 2, SCALAPACK_PGELSY_REAL_LABEL " workspace b");
        pgelsy_real_assert_int_array_eq(wrapper_jpvt, direct_jpvt, 2, SCALAPACK_PGELSY_REAL_LABEL " workspace jpvt");
        pgelsy_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGELSY_REAL_LABEL " workspace work");
    }
}

static void test_zero_size_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": zero-size quick return matches direct call");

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
        int direct_jpvt[1] = {0};
        int wrapper_jpvt[1] = {0};
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSY_REAL_TYPE direct_a[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_a[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE direct_b[1] = {SCALAPACK_PGELSY_REAL_VALUE(7.0)};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_b[1] = {SCALAPACK_PGELSY_REAL_VALUE(7.0)};
        SCALAPACK_PGELSY_REAL_TYPE direct_work[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_work[1] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        pgelsy_real_fill_desc(desca, 300);
        pgelsy_real_fill_desc(descb, 400);

        SCALAPACK_PGELSY_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_jpvt, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_jpvt, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSY_REAL_LABEL " zero-size info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSY_REAL_LABEL " zero-size rank");
        pgelsy_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGELSY_REAL_LABEL " zero-size a");
        pgelsy_real_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGELSY_REAL_LABEL " zero-size b");
        pgelsy_real_assert_int_array_eq(wrapper_jpvt, direct_jpvt, 1, SCALAPACK_PGELSY_REAL_LABEL " zero-size jpvt");
        pgelsy_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGELSY_REAL_LABEL " zero-size work");
    }
}

static void test_exact_solve_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGELSY_REAL_LABEL ": exact 2x2 solve matches direct call");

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
        int direct_jpvt[2] = {0, 0};
        int wrapper_jpvt[2] = {0, 0};
        int rank_direct = -1;
        int rank_wrapper = -1;
        int lwork = 64;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PGELSY_REAL_TYPE direct_a[4] = {
            SCALAPACK_PGELSY_REAL_VALUE(2.0), SCALAPACK_PGELSY_REAL_VALUE(0.0),
            SCALAPACK_PGELSY_REAL_VALUE(0.0), SCALAPACK_PGELSY_REAL_VALUE(3.0)
        };
        SCALAPACK_PGELSY_REAL_TYPE wrapper_a[4];
        SCALAPACK_PGELSY_REAL_TYPE direct_b[2] = {SCALAPACK_PGELSY_REAL_VALUE(2.0), SCALAPACK_PGELSY_REAL_VALUE(1.5)};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_b[2];
        SCALAPACK_PGELSY_REAL_TYPE direct_work[64] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE wrapper_work[64] = {0.0};
        SCALAPACK_PGELSY_REAL_TYPE rcond = -1.0;

        pgelsy_real_fill_desc(desca, 500);
        pgelsy_real_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGELSY_REAL_DIRECT_FN(&m, &n, &nrhs, direct_a, &lda, direct_b, &ldb, direct_jpvt, &rcond,
                                        &rank_direct, direct_work, &lwork, &info_direct);
        SCALAPACK_PGELSY_REAL_FN(&m, &n, &nrhs, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                                 wrapper_jpvt, &rcond, &rank_wrapper, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGELSY_REAL_LABEL " exact solve info");
        ASSERT_EQ_INT(rank_wrapper, rank_direct, SCALAPACK_PGELSY_REAL_LABEL " exact solve rank");
        pgelsy_real_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGELSY_REAL_LABEL " exact solve a");
        pgelsy_real_assert_array_eq(wrapper_b, direct_b, 2, SCALAPACK_PGELSY_REAL_LABEL " exact solve b");
        pgelsy_real_assert_int_array_eq(wrapper_jpvt, direct_jpvt, 2, SCALAPACK_PGELSY_REAL_LABEL " exact solve jpvt");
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
    print_test_summary(SCALAPACK_PGELSY_REAL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}