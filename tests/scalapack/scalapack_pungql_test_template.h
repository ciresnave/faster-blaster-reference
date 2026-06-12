#ifndef SCALAPACK_PUNGQL_FN
#error SCALAPACK_PUNGQL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQL_DIRECT_FN
#error SCALAPACK_PUNGQL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQL_LABEL
#error SCALAPACK_PUNGQL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQL_VALUE_TYPE
#error SCALAPACK_PUNGQL_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQL_VALUE
#error SCALAPACK_PUNGQL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQL_ASSERT_EQ
#error SCALAPACK_PUNGQL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pungql_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 23;
    }
}

static void pungql_assert_array_eq(const SCALAPACK_PUNGQL_VALUE_TYPE *actual,
                                   const SCALAPACK_PUNGQL_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PUNGQL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_builds_unitary_column_like_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PUNGQL_LABEL " basic");
    TEST_CASE(SCALAPACK_PUNGQL_LABEL ": builds a unitary column like direct routine");

    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 2;
    int lwork = 1;
    int ia = 13;
    int ja = 15;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQL_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNGQL_VALUE(9.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNGQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };

    pungql_fill_desc(desca, 101);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PUNGQL_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQL_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQL_LABEL " unitary-column info");
    pungql_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNGQL_LABEL " unitary-column a");
    pungql_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQL_LABEL " unitary-column work");
}

static void test_workspace_query_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGQL_LABEL ": workspace query matches direct routine");

    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 2;
    int lwork = -1;
    int ia = 17;
    int ja = 19;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQL_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNGQL_VALUE(9.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_a[2];
    SCALAPACK_PUNGQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };

    pungql_fill_desc(desca, 201);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PUNGQL_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQL_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQL_LABEL " query info");
    pungql_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNGQL_LABEL " query a");
    pungql_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQL_LABEL " query work");
}

static void test_quick_return_when_n_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGQL_LABEL ": quick return when n = 0 matches direct routine");

    int m = 2;
    int n = 0;
    int k = 0;
    int lda = 2;
    int lwork = 1;
    int ia = 23;
    int ja = 25;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQL_VALUE_TYPE direct_a[2] = {
        SCALAPACK_PUNGQL_VALUE(7.0, 7.0),
        SCALAPACK_PUNGQL_VALUE(8.0, 8.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_a[2] = {
        SCALAPACK_PUNGQL_VALUE(7.0, 7.0),
        SCALAPACK_PUNGQL_VALUE(8.0, 8.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };

    pungql_fill_desc(desca, 301);

    SCALAPACK_PUNGQL_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQL_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQL_LABEL " n-zero info");
    pungql_assert_array_eq(wrapper_a, direct_a, 2, SCALAPACK_PUNGQL_LABEL " n-zero a");
    pungql_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQL_LABEL " n-zero work");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PUNGQL_LABEL ": offset and descriptor changes do not alter results");

    int m = 2;
    int n = 1;
    int k = 1;
    int lwork = 1;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 31;
    int ja2 = 33;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    SCALAPACK_PUNGQL_VALUE_TYPE a1[2] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNGQL_VALUE(9.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE a2[2] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNGQL_VALUE(9.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE work1[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQL_VALUE_TYPE work2[1] = {
        SCALAPACK_PUNGQL_VALUE(0.0, 0.0)
    };

    pungql_fill_desc(desca1, 401);
    pungql_fill_desc(desca2, 1401);

    SCALAPACK_PUNGQL_FN(&m, &n, &k, a1, &ia1, &ja1, desca1, tau, work1, &lwork, &info1);
    SCALAPACK_PUNGQL_FN(&m, &n, &k, a2, &ia2, &ja2, desca2, tau, work2, &lwork, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PUNGQL_LABEL " ignored-offset info");
    pungql_assert_array_eq(a2, a1, 2, SCALAPACK_PUNGQL_LABEL " ignored-offset a");
    pungql_assert_array_eq(work2, work1, 1, SCALAPACK_PUNGQL_LABEL " ignored-offset work");
}

int main(void) {
    test_builds_unitary_column_like_direct_routine();
    test_workspace_query_matches_direct_routine();
    test_quick_return_when_n_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PUNGQL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
