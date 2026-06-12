#ifndef SCALAPACK_PGEBRD_REAL_FN
#error SCALAPACK_PGEBRD_REAL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEBRD_REAL_DIRECT_FN
#error SCALAPACK_PGEBRD_REAL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEBRD_REAL_LABEL
#error SCALAPACK_PGEBRD_REAL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEBRD_REAL_TYPE
#error SCALAPACK_PGEBRD_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEBRD_REAL_VALUE
#error SCALAPACK_PGEBRD_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEBRD_REAL_ASSERT_EQ
#error SCALAPACK_PGEBRD_REAL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pgebrd_real_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgebrd_real_assert_array_eq(const SCALAPACK_PGEBRD_REAL_TYPE *actual,
                                        const SCALAPACK_PGEBRD_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEBRD_REAL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_invalid_m_sets_info_minus_one(void) {
    TEST_SUITE(SCALAPACK_PGEBRD_REAL_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": invalid m sets info=-1");

    {
        int m = -1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 123;
        SCALAPACK_PGEBRD_REAL_TYPE a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE d[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE e[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE tauq[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE taup[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE work[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};

        SCALAPACK_PGEBRD_REAL_FN(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, SCALAPACK_PGEBRD_REAL_LABEL " invalid m info");
    }
}

static void test_invalid_n_sets_info_minus_two(void) {
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": invalid n sets info=-2");

    {
        int m = 1;
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 123;
        SCALAPACK_PGEBRD_REAL_TYPE a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE d[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE e[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE tauq[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE taup[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE work[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};

        SCALAPACK_PGEBRD_REAL_FN(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PGEBRD_REAL_LABEL " invalid n info");
    }
}

static void test_invalid_lwork_sets_info_minus_ten(void) {
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": invalid lwork sets info=-10");

    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 0;
        int info = 123;
        SCALAPACK_PGEBRD_REAL_TYPE a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(1.0)};
        SCALAPACK_PGEBRD_REAL_TYPE d[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE e[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE tauq[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE taup[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE work[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};

        SCALAPACK_PGEBRD_REAL_FN(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);

        ASSERT_EQ_INT(info, -10, SCALAPACK_PGEBRD_REAL_LABEL " invalid lwork info");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": workspace query matches direct call");

    {
        int m = 3;
        int n = 2;
        int lda = 3;
        int ia = 11;
        int ja = 13;
        int desca[9];
        int lwork = -1;
        int info_direct = -1;
        int info_wrapper = -1;
        SCALAPACK_PGEBRD_REAL_TYPE direct_a[6] = {
            SCALAPACK_PGEBRD_REAL_VALUE(1.0), SCALAPACK_PGEBRD_REAL_VALUE(2.0), SCALAPACK_PGEBRD_REAL_VALUE(3.0),
            SCALAPACK_PGEBRD_REAL_VALUE(4.0), SCALAPACK_PGEBRD_REAL_VALUE(5.0), SCALAPACK_PGEBRD_REAL_VALUE(6.0)
        };
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_a[6];
        SCALAPACK_PGEBRD_REAL_TYPE direct_d[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_d[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_e[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_e[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_tauq[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_tauq[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_taup[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_taup[2] = {0.0, 0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_work[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_work[1] = {SCALAPACK_PGEBRD_REAL_VALUE(0.0)};

        pgebrd_real_fill_desc(desca, 100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEBRD_REAL_DIRECT_FN(&m, &n, direct_a, &lda, direct_d, direct_e, direct_tauq, direct_taup,
                                        direct_work, &lwork, &info_direct);
        SCALAPACK_PGEBRD_REAL_FN(&m, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tauq,
                                 wrapper_taup, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEBRD_REAL_LABEL " workspace info");
        pgebrd_real_assert_array_eq(wrapper_a, direct_a, 6, SCALAPACK_PGEBRD_REAL_LABEL " workspace a");
        pgebrd_real_assert_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PGEBRD_REAL_LABEL " workspace d");
        pgebrd_real_assert_array_eq(wrapper_e, direct_e, 2, SCALAPACK_PGEBRD_REAL_LABEL " workspace e");
        pgebrd_real_assert_array_eq(wrapper_tauq, direct_tauq, 2, SCALAPACK_PGEBRD_REAL_LABEL " workspace tauq");
        pgebrd_real_assert_array_eq(wrapper_taup, direct_taup, 2, SCALAPACK_PGEBRD_REAL_LABEL " workspace taup");
        pgebrd_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEBRD_REAL_LABEL " workspace work");
    }
}

static void test_zero_m_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": m=0 quick return matches direct call");

    {
        int m = 0;
        int n = 2;
        int lda = 1;
        int ia = 21;
        int ja = 23;
        int desca[9];
        int lwork = 1;
        int info_direct = -1;
        int info_wrapper = -1;
        SCALAPACK_PGEBRD_REAL_TYPE direct_a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(1.0)};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(1.0)};
        SCALAPACK_PGEBRD_REAL_TYPE direct_d[1] = {-0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_d[1] = {-0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_e[1] = {3.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_e[1] = {3.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_tauq[1] = {4.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_tauq[1] = {4.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_taup[1] = {5.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_taup[1] = {5.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_work[1] = {6.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_work[1] = {6.0};

        pgebrd_real_fill_desc(desca, 200);

        SCALAPACK_PGEBRD_REAL_DIRECT_FN(&m, &n, direct_a, &lda, direct_d, direct_e, direct_tauq, direct_taup,
                                        direct_work, &lwork, &info_direct);
        SCALAPACK_PGEBRD_REAL_FN(&m, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tauq,
                                 wrapper_taup, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEBRD_REAL_LABEL " m-zero info");
        pgebrd_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero a");
        pgebrd_real_assert_array_eq(wrapper_d, direct_d, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero d");
        pgebrd_real_assert_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero e");
        pgebrd_real_assert_array_eq(wrapper_tauq, direct_tauq, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero tauq");
        pgebrd_real_assert_array_eq(wrapper_taup, direct_taup, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero taup");
        pgebrd_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEBRD_REAL_LABEL " m-zero work");
    }
}

static void test_exact_1x1_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEBRD_REAL_LABEL ": exact 1x1 reduction matches direct call");

    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ia = 31;
        int ja = 33;
        int desca[9];
        int lwork = 1;
        int info_direct = -1;
        int info_wrapper = -1;
        SCALAPACK_PGEBRD_REAL_TYPE direct_a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(-3.0)};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_a[1] = {SCALAPACK_PGEBRD_REAL_VALUE(-3.0)};
        SCALAPACK_PGEBRD_REAL_TYPE direct_d[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_d[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_e[1] = {7.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_e[1] = {7.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_tauq[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_tauq[1] = {0.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_taup[1] = {5.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_taup[1] = {5.0};
        SCALAPACK_PGEBRD_REAL_TYPE direct_work[1] = {7.0};
        SCALAPACK_PGEBRD_REAL_TYPE wrapper_work[1] = {7.0};

        pgebrd_real_fill_desc(desca, 300);

        SCALAPACK_PGEBRD_REAL_DIRECT_FN(&m, &n, direct_a, &lda, direct_d, direct_e, direct_tauq, direct_taup,
                                        direct_work, &lwork, &info_direct);
        SCALAPACK_PGEBRD_REAL_FN(&m, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tauq,
                                 wrapper_taup, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 info");
        pgebrd_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 a");
        pgebrd_real_assert_array_eq(wrapper_d, direct_d, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 d");
        pgebrd_real_assert_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 e");
        pgebrd_real_assert_array_eq(wrapper_tauq, direct_tauq, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 tauq");
        pgebrd_real_assert_array_eq(wrapper_taup, direct_taup, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 taup");
        pgebrd_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEBRD_REAL_LABEL " 1x1 work");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_invalid_m_sets_info_minus_one();
    test_invalid_n_sets_info_minus_two();
    test_invalid_lwork_sets_info_minus_ten();
    test_workspace_query_matches_direct();
    test_zero_m_quick_return_matches_direct();
    test_exact_1x1_matches_direct();
    print_test_summary(SCALAPACK_PGEBRD_REAL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}