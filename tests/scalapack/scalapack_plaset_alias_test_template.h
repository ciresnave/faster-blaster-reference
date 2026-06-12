#ifndef SCALAPACK_PLASET_FN
#error SCALAPACK_PLASET_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASET_ALIAS_FN
#error SCALAPACK_PLASET_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASET_LABEL
#error SCALAPACK_PLASET_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASET_VALUE_TYPE
#error SCALAPACK_PLASET_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASET_VALUE
#error SCALAPACK_PLASET_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLASET_ASSERT_EQ
#error SCALAPACK_PLASET_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plaset_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 7;
    }
}

static void plaset_assert_array_eq(const SCALAPACK_PLASET_VALUE_TYPE *actual,
                                   const SCALAPACK_PLASET_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLASET_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_all_entries_match_alias_and_expected(void) {
    TEST_SUITE(SCALAPACK_PLASET_LABEL " basic");
    TEST_CASE(SCALAPACK_PLASET_LABEL ": full-matrix set matches alias and expected values");

    char uplo = 'A';
    int m = 2;
    int n = 3;
    int ia = 3;
    int ja = 5;
    int desca[9];
    SCALAPACK_PLASET_VALUE_TYPE alpha = SCALAPACK_PLASET_VALUE(1.0, -2.0);
    SCALAPACK_PLASET_VALUE_TYPE beta = SCALAPACK_PLASET_VALUE(5.0, 3.0);
    SCALAPACK_PLASET_VALUE_TYPE direct_a[6] = {
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0)
    };
    SCALAPACK_PLASET_VALUE_TYPE alias_a[6];
    const SCALAPACK_PLASET_VALUE_TYPE expected[6] = {
        SCALAPACK_PLASET_VALUE(5.0, 3.0),
        SCALAPACK_PLASET_VALUE(1.0, -2.0),
        SCALAPACK_PLASET_VALUE(1.0, -2.0),
        SCALAPACK_PLASET_VALUE(5.0, 3.0),
        SCALAPACK_PLASET_VALUE(1.0, -2.0),
        SCALAPACK_PLASET_VALUE(1.0, -2.0)
    };

    plaset_fill_desc(desca, 101);
    memcpy(alias_a, direct_a, sizeof(direct_a));

    SCALAPACK_PLASET_FN(&uplo, &m, &n, &alpha, &beta, direct_a, &ia, &ja, desca);
    SCALAPACK_PLASET_ALIAS_FN(&uplo, &m, &n, &alpha, &beta, alias_a, &ia, &ja, desca);

    plaset_assert_array_eq(alias_a, direct_a, 6, SCALAPACK_PLASET_LABEL " alias all");
    plaset_assert_array_eq(direct_a, expected, 6, SCALAPACK_PLASET_LABEL " expected all");
}

static void test_upper_triangle_matches_alias_and_expected(void) {
    TEST_CASE(SCALAPACK_PLASET_LABEL ": upper-triangular set matches alias and expected values");

    char uplo = 'U';
    int m = 3;
    int n = 2;
    int ia = 7;
    int ja = 9;
    int desca[9];
    SCALAPACK_PLASET_VALUE_TYPE alpha = SCALAPACK_PLASET_VALUE(-1.0, 0.5);
    SCALAPACK_PLASET_VALUE_TYPE beta = SCALAPACK_PLASET_VALUE(2.0, -0.25);
    SCALAPACK_PLASET_VALUE_TYPE direct_a[6] = {
        SCALAPACK_PLASET_VALUE(7.0, 0.0),
        SCALAPACK_PLASET_VALUE(8.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(10.0, 0.0),
        SCALAPACK_PLASET_VALUE(11.0, 0.0),
        SCALAPACK_PLASET_VALUE(12.0, 0.0)
    };
    SCALAPACK_PLASET_VALUE_TYPE alias_a[6];
    const SCALAPACK_PLASET_VALUE_TYPE expected[6] = {
        SCALAPACK_PLASET_VALUE(2.0, -0.25),
        SCALAPACK_PLASET_VALUE(8.0, 0.0),
        SCALAPACK_PLASET_VALUE(9.0, 0.0),
        SCALAPACK_PLASET_VALUE(-1.0, 0.5),
        SCALAPACK_PLASET_VALUE(2.0, -0.25),
        SCALAPACK_PLASET_VALUE(12.0, 0.0)
    };

    plaset_fill_desc(desca, 201);
    memcpy(alias_a, direct_a, sizeof(direct_a));

    SCALAPACK_PLASET_FN(&uplo, &m, &n, &alpha, &beta, direct_a, &ia, &ja, desca);
    SCALAPACK_PLASET_ALIAS_FN(&uplo, &m, &n, &alpha, &beta, alias_a, &ia, &ja, desca);

    plaset_assert_array_eq(alias_a, direct_a, 6, SCALAPACK_PLASET_LABEL " alias upper");
    plaset_assert_array_eq(direct_a, expected, 6, SCALAPACK_PLASET_LABEL " expected upper");
}

int main(void) {
    test_all_entries_match_alias_and_expected();
    test_upper_triangle_matches_alias_and_expected();
    print_test_summary(SCALAPACK_PLASET_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}