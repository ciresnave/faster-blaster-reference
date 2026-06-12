#ifndef OMATCOPY2_FN
#error OMATCOPY2_FN must be defined before including this template.
#endif

#ifndef OMATCOPY2_LABEL
#error OMATCOPY2_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY2_TYPE
#error OMATCOPY2_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY2_ASSERT_EQ
#error OMATCOPY2_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const OMATCOPY2_TYPE *actual, const OMATCOPY2_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);

        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            OMATCOPY2_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY2_LABEL " basic");
    TEST_CASE(OMATCOPY2_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATCOPY2_TYPE src[8] = {1.0, NAN, 2.0, NAN, 3.0, NAN, 4.0, NAN};
        OMATCOPY2_TYPE dest[10] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY2_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY2_FN('R', 'N', 0, 2, 1.0, src, 2, 2, dest, 3, 2);
        assert_buffer_matches(dest, expected, 10, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY2_LABEL ": null destination is ignored");
    {
        OMATCOPY2_TYPE src[8] = {1.0, NAN, 2.0, NAN, 3.0, NAN, 4.0, NAN};

        OMATCOPY2_FN('R', 'N', 2, 2, 1.0, src, 2, 2, NULL, 2, 1);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_zero_destination_stride_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY2_LABEL ": zero destination stride leaves destination unchanged");
    {
        OMATCOPY2_TYPE src[8] = {1.0, NAN, 2.0, NAN, 3.0, NAN, 4.0, NAN};
        OMATCOPY2_TYPE dest[10] = {9.0, NAN, 8.0, NAN, 7.0, NAN, 6.0, NAN, 5.0, NAN};
        OMATCOPY2_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY2_FN('R', 'N', 2, 2, 1.0, src, 2, 2, dest, 3, 0);
        assert_buffer_matches(dest, expected, 10, "zero destination stride");
    }
}

static void test_row_major_transpose_with_source_and_destination_stride_matches_expected_values(void) {
    TEST_CASE(OMATCOPY2_LABEL ": row-major transpose with source and destination stride matches expected values");
    {
        OMATCOPY2_TYPE src[8] = {1.0, NAN, 2.0, NAN, 3.0, NAN, 4.0, NAN};
        OMATCOPY2_TYPE dest[10] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY2_TYPE expected[10] = {0.5, NAN, 1.5, NAN, NAN, NAN, 1.0, NAN, 2.0, NAN};

        OMATCOPY2_FN('R', 'T', 2, 2, 0.5, src, 2, 2, dest, 3, 2);
        assert_buffer_matches(dest, expected, 10, "row-major transpose strided");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_zero_destination_stride_leaves_destination_unchanged();
    test_row_major_transpose_with_source_and_destination_stride_matches_expected_values();
    print_test_summary(OMATCOPY2_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
