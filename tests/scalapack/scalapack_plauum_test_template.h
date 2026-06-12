#ifndef SCALAPACK_PLAUUM_FN
#error SCALAPACK_PLAUUM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAUUM_DIRECT_FN
#error SCALAPACK_PLAUUM_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAUUM_LABEL
#error SCALAPACK_PLAUUM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAUUM_VALUE_TYPE
#error SCALAPACK_PLAUUM_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAUUM_VALUE
#error SCALAPACK_PLAUUM_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAUUM_ASSERT_EQ
#error SCALAPACK_PLAUUM_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plauum_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 19;
    }
}

static void plauum_assert_array_eq(const SCALAPACK_PLAUUM_VALUE_TYPE *actual,
                                   const SCALAPACK_PLAUUM_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLAUUM_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_upper_triangle_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLAUUM_LABEL " basic");
    TEST_CASE(SCALAPACK_PLAUUM_LABEL ": upper-triangular path matches direct routine");

    char uplo = 'U';
    int n = 2;
    int lda = 2;
    int ia = 13;
    int ja = 15;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PLAUUM_VALUE_TYPE direct_a[4] = {
        SCALAPACK_PLAUUM_VALUE(1.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(0.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(2.0, 1.0),
        SCALAPACK_PLAUUM_VALUE(3.0, 0.0)
    };
    SCALAPACK_PLAUUM_VALUE_TYPE wrapper_a[4];

    plauum_fill_desc(desca, 101);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PLAUUM_DIRECT_FN(&uplo, &n, direct_a, &lda, &direct_info);
    SCALAPACK_PLAUUM_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PLAUUM_LABEL " upper info");
    plauum_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PLAUUM_LABEL " upper a");
}

static void test_lower_triangle_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLAUUM_LABEL ": lower-triangular path matches direct routine");

    char uplo = 'L';
    int n = 2;
    int lda = 2;
    int ia = 17;
    int ja = 19;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PLAUUM_VALUE_TYPE direct_a[4] = {
        SCALAPACK_PLAUUM_VALUE(1.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(2.0, -1.0),
        SCALAPACK_PLAUUM_VALUE(0.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(3.0, 0.0)
    };
    SCALAPACK_PLAUUM_VALUE_TYPE wrapper_a[4];

    plauum_fill_desc(desca, 201);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));

    SCALAPACK_PLAUUM_DIRECT_FN(&uplo, &n, direct_a, &lda, &direct_info);
    SCALAPACK_PLAUUM_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PLAUUM_LABEL " lower info");
    plauum_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PLAUUM_LABEL " lower a");
}

static void test_quick_return_n_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLAUUM_LABEL ": quick return when n = 0 matches direct routine");

    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int ia = 23;
    int ja = 25;
    int desca[9];
    int direct_info = -1;
    int wrapper_info = -1;
    SCALAPACK_PLAUUM_VALUE_TYPE direct_a[1] = {
        SCALAPACK_PLAUUM_VALUE(9.0, 9.0)
    };
    SCALAPACK_PLAUUM_VALUE_TYPE wrapper_a[1] = {
        SCALAPACK_PLAUUM_VALUE(9.0, 9.0)
    };

    plauum_fill_desc(desca, 301);

    SCALAPACK_PLAUUM_DIRECT_FN(&uplo, &n, direct_a, &lda, &direct_info);
    SCALAPACK_PLAUUM_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, &wrapper_info);

    ASSERT_EQ_INT(wrapper_info, direct_info, SCALAPACK_PLAUUM_LABEL " n-zero info");
    plauum_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PLAUUM_LABEL " n-zero a");
}

static void test_offset_and_descriptor_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PLAUUM_LABEL ": offset and descriptor changes do not alter results");

    char uplo = 'U';
    int n = 2;
    int ia1 = 1;
    int ja1 = 1;
    int ia2 = 31;
    int ja2 = 33;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int desca2[9];
    SCALAPACK_PLAUUM_VALUE_TYPE a1[4] = {
        SCALAPACK_PLAUUM_VALUE(1.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(0.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(2.0, 1.0),
        SCALAPACK_PLAUUM_VALUE(3.0, 0.0)
    };
    SCALAPACK_PLAUUM_VALUE_TYPE a2[4] = {
        SCALAPACK_PLAUUM_VALUE(1.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(0.0, 0.0),
        SCALAPACK_PLAUUM_VALUE(2.0, 1.0),
        SCALAPACK_PLAUUM_VALUE(3.0, 0.0)
    };

    plauum_fill_desc(desca1, 401);
    plauum_fill_desc(desca2, 1401);

    SCALAPACK_PLAUUM_FN(&uplo, &n, a1, &ia1, &ja1, desca1, &info1);
    SCALAPACK_PLAUUM_FN(&uplo, &n, a2, &ia2, &ja2, desca2, &info2);

    ASSERT_EQ_INT(info2, info1, SCALAPACK_PLAUUM_LABEL " ignored-offset info");
    plauum_assert_array_eq(a2, a1, 4, SCALAPACK_PLAUUM_LABEL " ignored-offset a");
}

int main(void) {
    test_upper_triangle_matches_direct_routine();
    test_lower_triangle_matches_direct_routine();
    test_quick_return_n_zero_matches_direct_routine();
    test_offset_and_descriptor_changes_do_not_alter_results();
    print_test_summary(SCALAPACK_PLAUUM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
