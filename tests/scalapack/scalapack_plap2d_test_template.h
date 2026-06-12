#ifndef SCALAPACK_PLAP2D_FN
#error SCALAPACK_PLAP2D_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_ALIAS_FN
#error SCALAPACK_PLAP2D_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_LABEL
#error SCALAPACK_PLAP2D_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_INPUT_TYPE
#error SCALAPACK_PLAP2D_INPUT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_OUTPUT_TYPE
#error SCALAPACK_PLAP2D_OUTPUT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_INPUT_VALUE
#error SCALAPACK_PLAP2D_INPUT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_OUTPUT_VALUE
#error SCALAPACK_PLAP2D_OUTPUT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAP2D_ASSERT_EQ
#error SCALAPACK_PLAP2D_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void plap2d_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 5;
    }
}

static void plap2d_assert_array_eq(const SCALAPACK_PLAP2D_OUTPUT_TYPE *actual,
                                   const SCALAPACK_PLAP2D_OUTPUT_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLAP2D_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_rectangular_conversion_sets_info_and_preserves_trailing(void) {
    TEST_SUITE(SCALAPACK_PLAP2D_LABEL " basic");
    TEST_CASE(SCALAPACK_PLAP2D_LABEL
              ": rectangular conversion copies all elements and leaves trailing sentinels");

    int m = 2;
    int n = 3;
    int ia = 5;
    int ja = 7;
    int ib = 11;
    int jb = 13;
    int info = -9;
    int desca[9];
    int descb[9];
    SCALAPACK_PLAP2D_INPUT_TYPE a[6] = {
        SCALAPACK_PLAP2D_INPUT_VALUE(1.25, -2.5),
        SCALAPACK_PLAP2D_INPUT_VALUE(3.0, 4.5),
        SCALAPACK_PLAP2D_INPUT_VALUE(-5.75, 6.125),
        SCALAPACK_PLAP2D_INPUT_VALUE(7.5, -8.25),
        SCALAPACK_PLAP2D_INPUT_VALUE(9.875, 0.5),
        SCALAPACK_PLAP2D_INPUT_VALUE(-10.0, 11.0)
    };
    SCALAPACK_PLAP2D_OUTPUT_TYPE b[8] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(99.0, 1.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-77.0, 33.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(44.0, -55.0)
    };
    const SCALAPACK_PLAP2D_OUTPUT_TYPE expected[8] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(1.25, -2.5),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(3.0, 4.5),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-5.75, 6.125),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(7.5, -8.25),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(9.875, 0.5),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-10.0, 11.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-77.0, 33.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(44.0, -55.0)
    };

    plap2d_fill_desc(desca, 17);
    plap2d_fill_desc(descb, 71);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

    ASSERT_EQ_INT(info, 0, SCALAPACK_PLAP2D_LABEL " info reset");
    plap2d_assert_array_eq(b, expected, 8, SCALAPACK_PLAP2D_LABEL " rectangular b");
}

static void test_offsets_and_descriptors_are_ignored(void) {
    TEST_CASE(SCALAPACK_PLAP2D_LABEL
              ": descriptor and offset changes do not alter the copied result");

    int m = 2;
    int n = 2;
    int ia1 = 1;
    int ja1 = 1;
    int ib1 = 1;
    int jb1 = 1;
    int ia2 = 9;
    int ja2 = 4;
    int ib2 = 6;
    int jb2 = 8;
    int info1 = -1;
    int info2 = -1;
    int desca1[9];
    int descb1[9];
    int desca2[9];
    int descb2[9];
    SCALAPACK_PLAP2D_INPUT_TYPE a[4] = {
        SCALAPACK_PLAP2D_INPUT_VALUE(-1.0, 2.0),
        SCALAPACK_PLAP2D_INPUT_VALUE(3.5, -4.5),
        SCALAPACK_PLAP2D_INPUT_VALUE(5.25, 6.75),
        SCALAPACK_PLAP2D_INPUT_VALUE(-7.125, -8.875)
    };
    SCALAPACK_PLAP2D_OUTPUT_TYPE b1[4] = {0};
    SCALAPACK_PLAP2D_OUTPUT_TYPE b2[4] = {0};

    plap2d_fill_desc(desca1, 3);
    plap2d_fill_desc(descb1, 23);
    plap2d_fill_desc(desca2, 103);
    plap2d_fill_desc(descb2, 203);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &ia1, &ja1, desca1, b1, &ib1, &jb1, descb1, &info1);
    SCALAPACK_PLAP2D_FN(&m, &n, a, &ia2, &ja2, desca2, b2, &ib2, &jb2, descb2, &info2);

    ASSERT_EQ_INT(info1, 0, SCALAPACK_PLAP2D_LABEL " info1 reset");
    ASSERT_EQ_INT(info2, 0, SCALAPACK_PLAP2D_LABEL " info2 reset");
    plap2d_assert_array_eq(b1, b2, 4, SCALAPACK_PLAP2D_LABEL " ignored offsets b");
}

static void test_alias_matches_underscore_entry(void) {
    TEST_CASE(SCALAPACK_PLAP2D_LABEL ": alias entry matches underscore entry");

    int m = 3;
    int n = 1;
    int ia = 12;
    int ja = 2;
    int ib = 14;
    int jb = 6;
    int info_direct = -1;
    int info_alias = -1;
    int desca[9];
    int descb[9];
    SCALAPACK_PLAP2D_INPUT_TYPE a[3] = {
        SCALAPACK_PLAP2D_INPUT_VALUE(2.0, -1.0),
        SCALAPACK_PLAP2D_INPUT_VALUE(-3.75, 4.25),
        SCALAPACK_PLAP2D_INPUT_VALUE(5.5, 6.5)
    };
    SCALAPACK_PLAP2D_OUTPUT_TYPE direct_b[3] = {0};
    SCALAPACK_PLAP2D_OUTPUT_TYPE alias_b[3] = {0};

    plap2d_fill_desc(desca, 41);
    plap2d_fill_desc(descb, 61);

    SCALAPACK_PLAP2D_FN(
        &m, &n, a, &ia, &ja, desca, direct_b, &ib, &jb, descb, &info_direct);
    SCALAPACK_PLAP2D_ALIAS_FN(
        &m, &n, a, &ia, &ja, desca, alias_b, &ib, &jb, descb, &info_alias);

    ASSERT_EQ_INT(info_direct, 0, SCALAPACK_PLAP2D_LABEL " direct info reset");
    ASSERT_EQ_INT(info_alias, 0, SCALAPACK_PLAP2D_LABEL " alias info reset");
    plap2d_assert_array_eq(alias_b, direct_b, 3, SCALAPACK_PLAP2D_LABEL " alias b");
}

static void test_zero_rows_preserve_output_and_reset_info(void) {
    TEST_CASE(SCALAPACK_PLAP2D_LABEL ": zero rows preserve output while resetting info");

    int m = 0;
    int n = 4;
    int ia = 2;
    int ja = 9;
    int ib = 3;
    int jb = 7;
    int info = 123;
    int desca[9];
    int descb[9];
    SCALAPACK_PLAP2D_INPUT_TYPE a[1] = {SCALAPACK_PLAP2D_INPUT_VALUE(1.0, 1.0)};
    SCALAPACK_PLAP2D_OUTPUT_TYPE b[2] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(12.0, -3.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-4.0, 5.0)
    };
    const SCALAPACK_PLAP2D_OUTPUT_TYPE expected[2] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(12.0, -3.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-4.0, 5.0)
    };

    plap2d_fill_desc(desca, 81);
    plap2d_fill_desc(descb, 91);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

    ASSERT_EQ_INT(info, 0, SCALAPACK_PLAP2D_LABEL " zero-row info reset");
    plap2d_assert_array_eq(b, expected, 2, SCALAPACK_PLAP2D_LABEL " zero-row b");
}

static void test_zero_columns_preserve_output_and_reset_info(void) {
    TEST_CASE(SCALAPACK_PLAP2D_LABEL
              ": zero columns preserve output while resetting info");

    int m = 3;
    int n = 0;
    int ia = 4;
    int ja = 6;
    int ib = 8;
    int jb = 10;
    int info = -321;
    int desca[9];
    int descb[9];
    SCALAPACK_PLAP2D_INPUT_TYPE a[1] = {SCALAPACK_PLAP2D_INPUT_VALUE(-2.0, 7.0)};
    SCALAPACK_PLAP2D_OUTPUT_TYPE b[2] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(6.0, 6.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-8.0, -8.0)
    };
    const SCALAPACK_PLAP2D_OUTPUT_TYPE expected[2] = {
        SCALAPACK_PLAP2D_OUTPUT_VALUE(6.0, 6.0),
        SCALAPACK_PLAP2D_OUTPUT_VALUE(-8.0, -8.0)
    };

    plap2d_fill_desc(desca, 111);
    plap2d_fill_desc(descb, 141);

    SCALAPACK_PLAP2D_FN(&m, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);

    ASSERT_EQ_INT(info, 0, SCALAPACK_PLAP2D_LABEL " zero-column info reset");
    plap2d_assert_array_eq(b, expected, 2, SCALAPACK_PLAP2D_LABEL " zero-column b");
}

int main(void) {
    test_rectangular_conversion_sets_info_and_preserves_trailing();
    test_offsets_and_descriptors_are_ignored();
    test_alias_matches_underscore_entry();
    test_zero_rows_preserve_output_and_reset_info();
    test_zero_columns_preserve_output_and_reset_info();
    print_test_summary(SCALAPACK_PLAP2D_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}