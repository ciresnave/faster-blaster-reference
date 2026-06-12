#ifndef SCALAPACK_PUNMRQ_FN
#error SCALAPACK_PUNMRQ_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMRQ_DIRECT_FN
#error SCALAPACK_PUNMRQ_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMRQ_LABEL
#error SCALAPACK_PUNMRQ_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMRQ_VALUE_TYPE
#error SCALAPACK_PUNMRQ_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMRQ_VALUE
#error SCALAPACK_PUNMRQ_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMRQ_ASSERT_EQ
#error SCALAPACK_PUNMRQ_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void punmrq_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 37;
    }
}

static void punmrq_assert_array_eq(const SCALAPACK_PUNMRQ_VALUE_TYPE *actual,
                                   const SCALAPACK_PUNMRQ_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PUNMRQ_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_right_application_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PUNMRQ_LABEL " basic");
    TEST_CASE(SCALAPACK_PUNMRQ_LABEL ": right application matches direct routine");

    char side = 'R';
    char trans = 'N';
    int m = 1;
    int n = 2;
    int k = 1;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int ia = 21;
    int ja = 23;
    int ic = 25;
    int jc = 27;
    int desca[9];
    int descc[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_c[2] = {
        SCALAPACK_PUNMRQ_VALUE(2.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(3.0, 1.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_c[2];
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };

    punmrq_fill_desc(desca, 101);
    punmrq_fill_desc(descc, 201);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PUNMRQ_DIRECT_FN(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work,
                               &lwork, &direct_info);
    SCALAPACK_PUNMRQ_FN(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc,
                        descc, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMRQ_LABEL " right info");
    punmrq_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNMRQ_LABEL " right a");
    punmrq_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PUNMRQ_LABEL " right tau");
    punmrq_assert_array_eq(wrapper_c, direct_c, 2, SCALAPACK_PUNMRQ_LABEL " right c");
    punmrq_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNMRQ_LABEL " right work");
}

static void test_workspace_query_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNMRQ_LABEL ": workspace query matches direct routine");

    char side = 'R';
    char trans = 'N';
    int m = 1;
    int n = 2;
    int k = 1;
    int lda = 1;
    int ldc = 1;
    int lwork = -1;
    int ia = 29;
    int ja = 31;
    int ic = 33;
    int jc = 35;
    int desca[9];
    int descc[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_c[2] = {
        SCALAPACK_PUNMRQ_VALUE(2.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(3.0, 1.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_c[2];
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };

    punmrq_fill_desc(desca, 301);
    punmrq_fill_desc(descc, 401);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PUNMRQ_DIRECT_FN(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work,
                               &lwork, &direct_info);
    SCALAPACK_PUNMRQ_FN(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc,
                        descc, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMRQ_LABEL " query info");
    punmrq_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNMRQ_LABEL " query a");
    punmrq_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PUNMRQ_LABEL " query tau");
    punmrq_assert_array_eq(wrapper_c, direct_c, 2, SCALAPACK_PUNMRQ_LABEL " query c");
    punmrq_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNMRQ_LABEL " query work");
}

static void test_quick_return_when_n_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNMRQ_LABEL ": quick return when n = 0 matches direct routine");

    char side = 'R';
    char trans = 'N';
    int m = 1;
    int n = 0;
    int k = 0;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int ia = 37;
    int ja = 39;
    int ic = 41;
    int jc = 43;
    int desca[9];
    int descc[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_tau[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_c[1] = {
        SCALAPACK_PUNMRQ_VALUE(5.0, -5.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_c[1] = {
        SCALAPACK_PUNMRQ_VALUE(5.0, -5.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };

    punmrq_fill_desc(desca, 501);
    punmrq_fill_desc(descc, 601);

    SCALAPACK_PUNMRQ_DIRECT_FN(&side, &trans, &m, &n, &k, direct_a, &lda, direct_tau, direct_c, &ldc, direct_work,
                               &lwork, &direct_info);
    SCALAPACK_PUNMRQ_FN(&side, &trans, &m, &n, &k, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_c, &ic, &jc,
                        descc, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMRQ_LABEL " n-zero info");
    punmrq_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PUNMRQ_LABEL " n-zero a");
    punmrq_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PUNMRQ_LABEL " n-zero tau");
    punmrq_assert_array_eq(wrapper_c, direct_c, 1, SCALAPACK_PUNMRQ_LABEL " n-zero c");
    punmrq_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNMRQ_LABEL " n-zero work");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PUNMRQ_LABEL ": offset and descriptor changes do not alter results");

    char side = 'R';
    char trans = 'N';
    int m = 1;
    int n = 2;
    int k = 1;
    int lwork = 1;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 51;
    int ja2 = 53;
    int ic1 = 1;
    int jc1 = 1;
    int ic2 = 55;
    int jc2 = 57;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    int descc1[9];
    int descc2[9];
    SCALAPACK_PUNMRQ_VALUE_TYPE a1[2] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE a2[2] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE tau1[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE tau2[1] = {
        SCALAPACK_PUNMRQ_VALUE(1.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE c1[2] = {
        SCALAPACK_PUNMRQ_VALUE(2.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(3.0, 1.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE c2[2] = {
        SCALAPACK_PUNMRQ_VALUE(2.0, 0.0),
        SCALAPACK_PUNMRQ_VALUE(3.0, 1.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE work1[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMRQ_VALUE_TYPE work2[1] = {
        SCALAPACK_PUNMRQ_VALUE(0.0, 0.0)
    };

    punmrq_fill_desc(desca1, 701);
    punmrq_fill_desc(desca2, 1701);
    punmrq_fill_desc(descc1, 801);
    punmrq_fill_desc(descc2, 1801);

    SCALAPACK_PUNMRQ_FN(&side, &trans, &m, &n, &k, a1, &ia1, &ja1, desca1, tau1, c1, &ic1, &jc1, descc1, work1,
                        &lwork, &info1);
    SCALAPACK_PUNMRQ_FN(&side, &trans, &m, &n, &k, a2, &ia2, &ja2, desca2, tau2, c2, &ic2, &jc2, descc2, work2,
                        &lwork, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PUNMRQ_LABEL " ignored-offset info");
    punmrq_assert_array_eq(a2, a1, 2, SCALAPACK_PUNMRQ_LABEL " ignored-offset a");
    punmrq_assert_array_eq(tau2, tau1, 1, SCALAPACK_PUNMRQ_LABEL " ignored-offset tau");
    punmrq_assert_array_eq(c2, c1, 2, SCALAPACK_PUNMRQ_LABEL " ignored-offset c");
    punmrq_assert_array_eq(work2, work1, 1, SCALAPACK_PUNMRQ_LABEL " ignored-offset work");
}

int main(void) {
    test_right_application_matches_direct_routine();
    test_workspace_query_matches_direct_routine();
    test_quick_return_when_n_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PUNMRQ_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
