#ifndef SCALAPACK_PUNGQR_FN
#error SCALAPACK_PUNGQR_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQR_DIRECT_FN
#error SCALAPACK_PUNGQR_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQR_LABEL
#error SCALAPACK_PUNGQR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQR_VALUE_TYPE
#error SCALAPACK_PUNGQR_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQR_VALUE
#error SCALAPACK_PUNGQR_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNGQR_ASSERT_EQ
#error SCALAPACK_PUNGQR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pungqr_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 27;
    }
}

static void pungqr_assert_array_eq(const SCALAPACK_PUNGQR_VALUE_TYPE *actual,
                                   const SCALAPACK_PUNGQR_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PUNGQR_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_identity_case_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PUNGQR_LABEL " basic");
    TEST_CASE(SCALAPACK_PUNGQR_LABEL ": identity case matches direct routine");

    int m = 1;
    int n = 1;
    int k = 1;
    int lda = 1;
    int lwork = 1;
    int ia = 1;
    int ja = 1;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQR_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };

    pungqr_fill_desc(desca, 101);

    SCALAPACK_PUNGQR_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQR_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQR_LABEL " identity info");
    pungqr_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PUNGQR_LABEL " identity a");
    pungqr_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQR_LABEL " identity work");
}

static void test_workspace_query_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGQR_LABEL ": workspace query matches direct routine");

    int m = 1;
    int n = 1;
    int k = 1;
    int lda = 1;
    int lwork = -1;
    int ia = 3;
    int ja = 5;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQR_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };

    pungqr_fill_desc(desca, 201);

    SCALAPACK_PUNGQR_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQR_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQR_LABEL " query info");
    pungqr_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PUNGQR_LABEL " query a");
    pungqr_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQR_LABEL " query work");
}

static void test_quick_return_when_m_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNGQR_LABEL ": quick return when m = 0 matches direct routine");

    int m = 0;
    int n = 0;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int ia = 7;
    int ja = 9;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNGQR_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PUNGQR_VALUE(6.0, 6.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PUNGQR_VALUE(6.0, 6.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };

    pungqr_fill_desc(desca, 301);

    SCALAPACK_PUNGQR_DIRECT_FN(&m, &n, &k, direct_a, &lda, tau, direct_work, &lwork, &direct_info);
    SCALAPACK_PUNGQR_FN(&m, &n, &k, wrapper_a, &ia, &ja, desca, tau, wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNGQR_LABEL " m-zero info");
    pungqr_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PUNGQR_LABEL " m-zero a");
    pungqr_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNGQR_LABEL " m-zero work");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PUNGQR_LABEL ": offset and descriptor changes do not alter results");

    int m = 1;
    int n = 1;
    int k = 1;
    int lwork = 1;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 11;
    int ja2 = 13;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    SCALAPACK_PUNGQR_VALUE_TYPE a1[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE a2[1] = {
        SCALAPACK_PUNGQR_VALUE(4.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE work1[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNGQR_VALUE_TYPE work2[1] = {
        SCALAPACK_PUNGQR_VALUE(0.0, 0.0)
    };

    pungqr_fill_desc(desca1, 401);
    pungqr_fill_desc(desca2, 1401);

    SCALAPACK_PUNGQR_FN(&m, &n, &k, a1, &ia1, &ja1, desca1, tau, work1, &lwork, &info1);
    SCALAPACK_PUNGQR_FN(&m, &n, &k, a2, &ia2, &ja2, desca2, tau, work2, &lwork, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PUNGQR_LABEL " ignored-offset info");
    pungqr_assert_array_eq(a2, a1, 1, SCALAPACK_PUNGQR_LABEL " ignored-offset a");
    pungqr_assert_array_eq(work2, work1, 1, SCALAPACK_PUNGQR_LABEL " ignored-offset work");
}

int main(void) {
    test_identity_case_matches_direct_routine();
    test_workspace_query_matches_direct_routine();
    test_quick_return_when_m_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PUNGQR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
