#ifndef IMATCOPY_BATCH_STRIDED_FN
#error IMATCOPY_BATCH_STRIDED_FN must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_LABEL
#error IMATCOPY_BATCH_STRIDED_LABEL must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_TYPE
#error IMATCOPY_BATCH_STRIDED_TYPE must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_ASSERT_EQ
#error IMATCOPY_BATCH_STRIDED_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const IMATCOPY_BATCH_STRIDED_TYPE *actual,
                                  const IMATCOPY_BATCH_STRIDED_TYPE *expected, int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            IMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_batch_quick_return_leaves_nan_buffer_unchanged(void) {
    TEST_SUITE(IMATCOPY_BATCH_STRIDED_LABEL " basic");
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": zero batch quick return leaves nan buffer unchanged");
    {
        IMATCOPY_BATCH_STRIDED_TYPE buffer[5] = {NAN, NAN, NAN, NAN, NAN};
        IMATCOPY_BATCH_STRIDED_TYPE expected[5];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, 1.0, buffer, 2, 2, 5, 0);
        assert_buffer_matches(buffer, expected, 5, "zero batch");
    }
}

static void test_null_buffer_is_ignored(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": null buffer is ignored");
    {
        IMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, 1.0, NULL, 2, 2, 5, 2);
        ASSERT_TRUE(1, "NULL buffer returns without crashing");
    }
}

static void test_zero_stride_leaves_buffer_unchanged(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": zero stride leaves buffer unchanged");
    {
        IMATCOPY_BATCH_STRIDED_TYPE buffer[10] = {1.0, 2.0, 3.0, 4.0, NAN, 5.0, 6.0, 7.0, 8.0, NAN};
        IMATCOPY_BATCH_STRIDED_TYPE expected[10];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_BATCH_STRIDED_FN('R', 'T', 2, 2, 2.0, buffer, 2, 2, 0, 2);
        assert_buffer_matches(buffer, expected, 10, "zero stride");
    }
}

static void test_row_major_transpose_with_explicit_stride_matches_expected_values(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": row-major transpose with explicit stride matches expected values");
    {
        IMATCOPY_BATCH_STRIDED_TYPE buffer[10] = {1.0, 2.0, 3.0, 4.0, NAN, 5.0, 6.0, 7.0, 8.0, NAN};
        IMATCOPY_BATCH_STRIDED_TYPE expected[10] = {2.0, 6.0, 4.0, 8.0, NAN, 10.0, 14.0, 12.0, 16.0, NAN};

        IMATCOPY_BATCH_STRIDED_FN('R', 'T', 2, 2, 2.0, buffer, 2, 2, 5, 2);
        assert_buffer_matches(buffer, expected, 10, "row-major explicit stride");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_buffer_unchanged();
    test_null_buffer_is_ignored();
    test_zero_stride_leaves_buffer_unchanged();
    test_row_major_transpose_with_explicit_stride_matches_expected_values();
    print_test_summary(IMATCOPY_BATCH_STRIDED_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
