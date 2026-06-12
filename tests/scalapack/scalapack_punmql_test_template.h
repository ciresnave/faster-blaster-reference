#ifndef SCALAPACK_PUNMQL_FN
#error SCALAPACK_PUNMQL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMQL_DIRECT_FN
#error SCALAPACK_PUNMQL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMQL_LABEL
#error SCALAPACK_PUNMQL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMQL_VALUE_TYPE
#error SCALAPACK_PUNMQL_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMQL_VALUE
#error SCALAPACK_PUNMQL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PUNMQL_ASSERT_EQ
#error SCALAPACK_PUNMQL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void punmql_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 31;
    }
}

static void punmql_assert_array_eq(const SCALAPACK_PUNMQL_VALUE_TYPE *actual,
                                   const SCALAPACK_PUNMQL_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PUNMQL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_left_application_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PUNMQL_LABEL " basic");
    TEST_CASE(SCALAPACK_PUNMQL_LABEL ": left application matches direct routine");

    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 1;
    int lda = 1;
    int ldc = 2;
    int lwork = 2;
    int ia = 21;
    int ja = 23;
    int ic = 25;
    int jc = 27;
    int desca[9];
    int descc[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNMQL_VALUE_TYPE a[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNMQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PUNMQL_VALUE(1.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(3.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(2.0, -1.0),
        SCALAPACK_PUNMQL_VALUE(4.0, 1.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_c[4];
    SCALAPACK_PUNMQL_VALUE_TYPE direct_work[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_work[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };

    punmql_fill_desc(desca, 101);
    punmql_fill_desc(descc, 201);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PUNMQL_DIRECT_FN(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork,
                               &direct_info);
    SCALAPACK_PUNMQL_FN(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc,
                        wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMQL_LABEL " left info");
    punmql_assert_array_eq(wrapper_c, direct_c, 4, SCALAPACK_PUNMQL_LABEL " left c");
    punmql_assert_array_eq(wrapper_work, direct_work, 2, SCALAPACK_PUNMQL_LABEL " left work");
}

static void test_workspace_query_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNMQL_LABEL ": workspace query matches direct routine");

    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 1;
    int lda = 1;
    int ldc = 2;
    int lwork = -1;
    int ia = 29;
    int ja = 31;
    int ic = 33;
    int jc = 35;
    int desca[9];
    int descc[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PUNMQL_VALUE_TYPE a[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNMQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PUNMQL_VALUE(1.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(3.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(2.0, -1.0),
        SCALAPACK_PUNMQL_VALUE(4.0, 1.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_c[4];
    SCALAPACK_PUNMQL_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };

    punmql_fill_desc(desca, 301);
    punmql_fill_desc(descc, 401);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PUNMQL_DIRECT_FN(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork,
                               &direct_info);
    SCALAPACK_PUNMQL_FN(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc,
                        wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMQL_LABEL " query info");
    punmql_assert_array_eq(wrapper_c, direct_c, 4, SCALAPACK_PUNMQL_LABEL " query c");
    punmql_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNMQL_LABEL " query work");
}

static void test_quick_return_when_m_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PUNMQL_LABEL ": quick return when m = 0 matches direct routine");

    char side = 'L';
    char trans = 'N';
    int m = 0;
    int n = 2;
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
    SCALAPACK_PUNMQL_VALUE_TYPE a[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE direct_c[1] = {
        SCALAPACK_PUNMQL_VALUE(5.0, -5.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_c[1] = {
        SCALAPACK_PUNMQL_VALUE(5.0, -5.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE direct_work[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE wrapper_work[1] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };

    punmql_fill_desc(desca, 501);
    punmql_fill_desc(descc, 601);

    SCALAPACK_PUNMQL_DIRECT_FN(&side, &trans, &m, &n, &k, a, &lda, tau, direct_c, &ldc, direct_work, &lwork,
                               &direct_info);
    SCALAPACK_PUNMQL_FN(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, wrapper_c, &ic, &jc, descc,
                        wrapper_work, &lwork, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PUNMQL_LABEL " m-zero info");
    punmql_assert_array_eq(wrapper_c, direct_c, 1, SCALAPACK_PUNMQL_LABEL " m-zero c");
    punmql_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PUNMQL_LABEL " m-zero work");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PUNMQL_LABEL ": offset and descriptor changes do not alter results");

    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 1;
    int lwork = 2;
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
    SCALAPACK_PUNMQL_VALUE_TYPE a[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE tau[1] = {
        SCALAPACK_PUNMQL_VALUE(2.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE c1[4] = {
        SCALAPACK_PUNMQL_VALUE(1.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(3.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(2.0, -1.0),
        SCALAPACK_PUNMQL_VALUE(4.0, 1.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE c2[4] = {
        SCALAPACK_PUNMQL_VALUE(1.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(3.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(2.0, -1.0),
        SCALAPACK_PUNMQL_VALUE(4.0, 1.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE work1[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };
    SCALAPACK_PUNMQL_VALUE_TYPE work2[2] = {
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0),
        SCALAPACK_PUNMQL_VALUE(0.0, 0.0)
    };

    punmql_fill_desc(desca1, 701);
    punmql_fill_desc(desca2, 1701);
    punmql_fill_desc(descc1, 801);
    punmql_fill_desc(descc2, 1801);

    SCALAPACK_PUNMQL_FN(&side, &trans, &m, &n, &k, a, &ia1, &ja1, desca1, tau, c1, &ic1, &jc1, descc1, work1,
                        &lwork, &info1);
    SCALAPACK_PUNMQL_FN(&side, &trans, &m, &n, &k, a, &ia2, &ja2, desca2, tau, c2, &ic2, &jc2, descc2, work2,
                        &lwork, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PUNMQL_LABEL " ignored-offset info");
    punmql_assert_array_eq(c2, c1, 4, SCALAPACK_PUNMQL_LABEL " ignored-offset c");
    punmql_assert_array_eq(work2, work1, 2, SCALAPACK_PUNMQL_LABEL " ignored-offset work");
}

int main(void) {
    test_left_application_matches_direct_routine();
    test_workspace_query_matches_direct_routine();
    test_quick_return_when_m_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PUNMQL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
