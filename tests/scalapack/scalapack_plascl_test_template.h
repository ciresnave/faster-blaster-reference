#ifndef SCALAPACK_PLASCL_FN
#error SCALAPACK_PLASCL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_DIRECT_FN
#error SCALAPACK_PLASCL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_LABEL
#error SCALAPACK_PLASCL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_REAL_TYPE
#error SCALAPACK_PLASCL_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_VALUE_TYPE
#error SCALAPACK_PLASCL_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_VALUE
#error SCALAPACK_PLASCL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASCL_ASSERT_EQ
#error SCALAPACK_PLASCL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void plascl_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 17;
    }
}

static void plascl_assert_array_eq(const SCALAPACK_PLASCL_VALUE_TYPE *actual,
                                   const SCALAPACK_PLASCL_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLASCL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_general_matrix_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLASCL_LABEL " basic");
    TEST_CASE(SCALAPACK_PLASCL_LABEL ": general matrix matches direct routine");

    char type = 'G';
    int kl = 0;
    int ku = 0;
    SCALAPACK_PLASCL_REAL_TYPE cfrom = (SCALAPACK_PLASCL_REAL_TYPE)2.0;
    SCALAPACK_PLASCL_REAL_TYPE cto = (SCALAPACK_PLASCL_REAL_TYPE)6.0;
    int m = 2;
    int n = 2;
    int lda = 2;
    int ia = 1;
    int ja = 1;
    int info_direct = -1;
    int info_wrapper = -1;
    int desca[9];
    SCALAPACK_PLASCL_VALUE_TYPE direct_a[4] = {
        SCALAPACK_PLASCL_VALUE(1.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 8.0)
    };
    SCALAPACK_PLASCL_VALUE_TYPE wrapper_a[4] = {
        SCALAPACK_PLASCL_VALUE(1.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 8.0)
    };

    plascl_fill_desc(desca, 101);

    SCALAPACK_PLASCL_DIRECT_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, direct_a, &lda, &info_direct);
    SCALAPACK_PLASCL_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, wrapper_a, &ia, &ja, desca, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PLASCL_LABEL " general info");
    plascl_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PLASCL_LABEL " general a");
}

static void test_hessenberg_matrix_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLASCL_LABEL ": Hessenberg matrix matches direct routine");

    char type = 'H';
    int kl = 0;
    int ku = 0;
    SCALAPACK_PLASCL_REAL_TYPE cfrom = (SCALAPACK_PLASCL_REAL_TYPE)1.0;
    SCALAPACK_PLASCL_REAL_TYPE cto = (SCALAPACK_PLASCL_REAL_TYPE)2.0;
    int m = 3;
    int n = 3;
    int lda = 3;
    int ia = 3;
    int ja = 5;
    int info_direct = -1;
    int info_wrapper = -1;
    int desca[9];
    SCALAPACK_PLASCL_VALUE_TYPE direct_a[9] = {
        SCALAPACK_PLASCL_VALUE(1.0, 1.0),
        SCALAPACK_PLASCL_VALUE(2.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 3.0),
        SCALAPACK_PLASCL_VALUE(4.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 5.0),
        SCALAPACK_PLASCL_VALUE(6.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 7.0),
        SCALAPACK_PLASCL_VALUE(8.0, 8.0),
        SCALAPACK_PLASCL_VALUE(9.0, 9.0)
    };
    SCALAPACK_PLASCL_VALUE_TYPE wrapper_a[9] = {
        SCALAPACK_PLASCL_VALUE(1.0, 1.0),
        SCALAPACK_PLASCL_VALUE(2.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 3.0),
        SCALAPACK_PLASCL_VALUE(4.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 5.0),
        SCALAPACK_PLASCL_VALUE(6.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 7.0),
        SCALAPACK_PLASCL_VALUE(8.0, 8.0),
        SCALAPACK_PLASCL_VALUE(9.0, 9.0)
    };

    plascl_fill_desc(desca, 201);

    SCALAPACK_PLASCL_DIRECT_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, direct_a, &lda, &info_direct);
    SCALAPACK_PLASCL_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, wrapper_a, &ia, &ja, desca, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PLASCL_LABEL " Hessenberg info");
    plascl_assert_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PLASCL_LABEL " Hessenberg a");
}

static void test_quick_return_when_m_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLASCL_LABEL ": quick return when m = 0 matches direct routine");

    char type = 'G';
    int kl = 0;
    int ku = 0;
    SCALAPACK_PLASCL_REAL_TYPE cfrom = (SCALAPACK_PLASCL_REAL_TYPE)2.0;
    SCALAPACK_PLASCL_REAL_TYPE cto = (SCALAPACK_PLASCL_REAL_TYPE)6.0;
    int m = 0;
    int n = 3;
    int lda = 1;
    int ia = 7;
    int ja = 9;
    int info_direct = -1;
    int info_wrapper = -1;
    int desca[9];
    SCALAPACK_PLASCL_VALUE_TYPE direct_a[3] = {
        SCALAPACK_PLASCL_VALUE(1.0, 1.0),
        SCALAPACK_PLASCL_VALUE(2.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 3.0)
    };
    SCALAPACK_PLASCL_VALUE_TYPE wrapper_a[3] = {
        SCALAPACK_PLASCL_VALUE(1.0, 1.0),
        SCALAPACK_PLASCL_VALUE(2.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 3.0)
    };

    plascl_fill_desc(desca, 301);

    SCALAPACK_PLASCL_DIRECT_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, direct_a, &lda, &info_direct);
    SCALAPACK_PLASCL_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, wrapper_a, &ia, &ja, desca, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PLASCL_LABEL " m-zero info");
    plascl_assert_array_eq(wrapper_a, direct_a, 3, SCALAPACK_PLASCL_LABEL " m-zero a");
}

static void test_offset_and_descriptor_inputs_are_ignored(void) {
    TEST_CASE(SCALAPACK_PLASCL_LABEL ": offset and descriptor changes do not alter results");

    char type = 'G';
    int kl = 0;
    int ku = 0;
    SCALAPACK_PLASCL_REAL_TYPE cfrom = (SCALAPACK_PLASCL_REAL_TYPE)2.0;
    SCALAPACK_PLASCL_REAL_TYPE cto = (SCALAPACK_PLASCL_REAL_TYPE)6.0;
    int m = 2;
    int n = 2;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 11;
    int ja2 = 13;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    SCALAPACK_PLASCL_VALUE_TYPE a1[4] = {
        SCALAPACK_PLASCL_VALUE(1.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 8.0)
    };
    SCALAPACK_PLASCL_VALUE_TYPE a2[4] = {
        SCALAPACK_PLASCL_VALUE(1.0, 2.0),
        SCALAPACK_PLASCL_VALUE(3.0, 4.0),
        SCALAPACK_PLASCL_VALUE(5.0, 6.0),
        SCALAPACK_PLASCL_VALUE(7.0, 8.0)
    };

    plascl_fill_desc(desca1, 401);
    plascl_fill_desc(desca2, 1401);

    SCALAPACK_PLASCL_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, a1, &ia1, &ja1, desca1, &info1);
    SCALAPACK_PLASCL_FN(&type, &kl, &ku, &cfrom, &cto, &m, &n, a2, &ia2, &ja2, desca2, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PLASCL_LABEL " ignored-offset info");
    plascl_assert_array_eq(a2, a1, 4, SCALAPACK_PLASCL_LABEL " ignored-offset a");
}

int main(void) {
    test_general_matrix_matches_direct_routine();
    test_hessenberg_matrix_matches_direct_routine();
    test_quick_return_when_m_zero_matches_direct_routine();
    test_offset_and_descriptor_inputs_are_ignored();
    print_test_summary(SCALAPACK_PLASCL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}