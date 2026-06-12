#ifndef SCALAPACK_PLAP2D_FN
#error SCALAPACK_PLAP2D_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_ALIAS_FN
#error SCALAPACK_PLAP2D_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_LABEL
#error SCALAPACK_PLAP2D_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_VALUE_TYPE
#error SCALAPACK_PLAP2D_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_VALUE
#error SCALAPACK_PLAP2D_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_ASSERT_EQ
#error SCALAPACK_PLAP2D_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void plap2d_real_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 5;
    }
}

static void plap2d_real_assert_array_eq(const SCALAPACK_PLAP2D_VALUE_TYPE *actual,
                                        const SCALAPACK_PLAP2D_VALUE_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLAP2D_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_rectangular_copy_preserves_trailing(void) {
    TEST_SUITE(SCALAPACK_PLAP2D_LABEL " basic");
    TEST_CASE(SCALAPACK_PLAP2D_LABEL ": rectangular copy preserves copied values and trailing sentinels");

    int m = 2;
    int n = 3;
    int lda = 2;
    int ib = 11;
    int jb = 13;
    int descb[9];
    const SCALAPACK_PLAP2D_VALUE_TYPE a[6] = {
        SCALAPACK_PLAP2D_VALUE(1.25, -2.5),
        SCALAPACK_PLAP2D_VALUE(3.0, 4.5),
        SCALAPACK_PLAP2D_VALUE(-5.75, 6.125),
        SCALAPACK_PLAP2D_VALUE(7.5, -8.25),
        SCALAPACK_PLAP2D_VALUE(9.875, 0.5),
        SCALAPACK_PLAP2D_VALUE(-10.0, 11.0)
    };
    SCALAPACK_PLAP2D_VALUE_TYPE b[8] = {
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_VALUE(-77.0, 33.0),
        SCALAPACK_PLAP2D_VALUE(44.0, -55.0)
    };
    const SCALAPACK_PLAP2D_VALUE_TYPE expected[8] = {
        SCALAPACK_PLAP2D_VALUE(1.25, -2.5),
        SCALAPACK_PLAP2D_VALUE(3.0, 4.5),
        SCALAPACK_PLAP2D_VALUE(-5.75, 6.125),
        SCALAPACK_PLAP2D_VALUE(7.5, -8.25),
        SCALAPACK_PLAP2D_VALUE(9.875, 0.5),
        SCALAPACK_PLAP2D_VALUE(-10.0, 11.0),
        SCALAPACK_PLAP2D_VALUE(-77.0, 33.0),
        SCALAPACK_PLAP2D_VALUE(44.0, -55.0)
    };

    plap2d_real_fill_desc(descb, 71);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &lda, b, &ib, &jb, descb);

    plap2d_real_assert_array_eq(b, expected, 8, SCALAPACK_PLAP2D_LABEL " rectangular b");
}

static void test_alias_matches_underscore_entry(void) {
    TEST_CASE(SCALAPACK_PLAP2D_LABEL ": alias entry matches underscore entry");

    int m = 3;
    int n = 1;
    int lda = 3;
    int ib = 14;
    int jb = 6;
    int descb[9];
    const SCALAPACK_PLAP2D_VALUE_TYPE a[3] = {
        SCALAPACK_PLAP2D_VALUE(2.0, -1.0),
        SCALAPACK_PLAP2D_VALUE(-3.75, 4.25),
        SCALAPACK_PLAP2D_VALUE(5.5, 6.5)
    };
    SCALAPACK_PLAP2D_VALUE_TYPE direct_b[3] = {0};
    SCALAPACK_PLAP2D_VALUE_TYPE alias_b[3] = {0};

    plap2d_real_fill_desc(descb, 61);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &lda, direct_b, &ib, &jb, descb);
    SCALAPACK_PLAP2D_ALIAS_FN(&m, &n, a, &lda, alias_b, &ib, &jb, descb);

    plap2d_real_assert_array_eq(alias_b, direct_b, 3, SCALAPACK_PLAP2D_LABEL " alias b");
}

int main(void) {
    test_rectangular_copy_preserves_trailing();
    test_alias_matches_underscore_entry();
    print_test_summary(SCALAPACK_PLAP2D_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}