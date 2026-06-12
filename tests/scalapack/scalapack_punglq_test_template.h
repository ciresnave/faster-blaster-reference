#ifndef SCALAPACK_PUNGLQ_FN
#error SCALAPACK_PUNGLQ_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGLQ_DIRECT_FN
#error SCALAPACK_PUNGLQ_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGLQ_LABEL
#error SCALAPACK_PUNGLQ_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGLQ_VALUE_TYPE
#error SCALAPACK_PUNGLQ_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGLQ_VALUE
#error SCALAPACK_PUNGLQ_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGLQ_ASSERT_EQ
#error SCALAPACK_PUNGLQ_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void punglq_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 21;
    }
}

static void punglq_assert_array_eq(const SCALAPACK_PUNGLQ_VALUE_TYPE *actual,
                                   const SCALAPACK_PUNGLQ_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PUNGLQ_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_builds_unitary_row_like_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PUNGLQ_LABEL " basic");
    TEST_CASE(SCALAPACK_PUNGLQ_LABEL ": builds a unitary row like direct routine");

    int m = 1;
    int n = 2;
    int k = 1;
    int lda = 1;
    int lwork = 2;
    int ia = 13;
    int ja = 15;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNGLQ_VALUE(9.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNGLQ_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGLQ_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_work[2] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_work[2] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };

    punglq_fill_desc(desca, 101);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PUNGLQ_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGLQ_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGLQ_LABEL " unitary-row info");
    punglq_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNGLQ_LABEL " unitary-row a");
    punglq_assert_array_eq(wrapper_work, direct_work, 2, SCALAPACK_PUNGLQ_LABEL " unitary-row work");
}

static void test_workspace_query_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGLQ_LABEL ": workspace query matches direct routine");

    int m = 1;
    int n = 2;
    int k = 1;
    int lda = 1;
    int lwork = -1;
    int ia = 17;
    int ja = 19;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNGLQ_VALUE(9.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNGLQ_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGLQ_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };

    punglq_fill_desc(desca, 201);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PUNGLQ_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGLQ_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGLQ_LABEL " query info");
    punglq_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNGLQ_LABEL " query a");
    punglq_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGLQ_LABEL " query work");
}

static void test_quick_return_when_m_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGLQ_LABEL ": quick return when m = 0 matches direct routine");

    int m = 0;
    int n = 2;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int ia = 23;
    int ja = 25;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PUNGLQ_VALUE(7.0, 7.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PUNGLQ_VALUE(7.0, 7.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };

    punglq_fill_desc(desca, 301);

    SCALAPACK_PUNGLQ_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGLQ_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGLQ_LABEL " m-zero info");
    punglq_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PUNGLQ_LABEL " m-zero a");
    punglq_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGLQ_LABEL " m-zero work");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PUNGLQ_LABEL ": offset and descriptor changes do not alter results");

    int m = 1;
    int n = 2;
    int k = 1;
    int lwork = 2;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 31;
    int ja2 = 33;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    SCALAPACK_PUNGLQ_VALUE_TYPE a1[2] = {
        SCALAPACK_PUNGLQ_VALUE(9.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE a2[2] = {
        SCALAPACK_PUNGLQ_VALUE(9.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGLQ_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE work1[2] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGLQ_VALUE_TYPE work2[2] = {
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0),
        SCALAPACK_PUNGLQ_VALUE(0.0, 0.0)
    };

    punglq_fill_desc(desca1, 401);
    punglq_fill_desc(desca2, 1401);

    SCALAPACK_PUNGLQ_FN(&m, &n, &k, a1, &ia1, &ja1, desca1, tau, work1, &lwork, &info1);
    SCALAPACK_PUNGLQ_FN(&m, &n, &k, a2, &ia2, &ja2, desca2, tau, work2, &lwork, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PUNGLQ_LABEL " ignored-offset info");
    punglq_assert_array_eq(a2, a1, 2, SCALAPACK_PUNGLQ_LABEL " ignored-offset a");
    punglq_assert_array_eq(work2, work1, 2, SCALAPACK_PUNGLQ_LABEL " ignored-offset work");
}

int main(void) {
    test_builds_unitary_row_like_direct_routine();
    test_workspace_query_matches_direct_routine();
    test_quick_return_when_m_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PUNGLQ_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
