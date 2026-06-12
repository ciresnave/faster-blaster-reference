#ifndef OMATCOPY_BATCH_STRIDED_FN
#error OMATCOPY_BATCH_STRIDED_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_LABEL
#error OMATCOPY_BATCH_STRIDED_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_TYPE
#error OMATCOPY_BATCH_STRIDED_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_ASSERT_EQ
#error OMATCOPY_BATCH_STRIDED_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const OMATCOPY_BATCH_STRIDED_TYPE *actual,
                                  const OMATCOPY_BATCH_STRIDED_TYPE *expected, int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            OMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_batch_quick_return_leaves_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_BATCH_STRIDED_LABEL " basic");
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": zero batch quick return leaves nan destination unchanged");
    {
        OMATCOPY_BATCH_STRIDED_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};
        OMATCOPY_BATCH_STRIDED_TYPE dest[5] = {NAN, NAN, NAN, NAN, NAN};
        OMATCOPY_BATCH_STRIDED_TYPE expected[5];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, 1.0, src, 2, 5, dest, 2, 5, 0);
        assert_buffer_matches(dest, expected, 5, "zero batch");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": null destination is ignored");
    {
        OMATCOPY_BATCH_STRIDED_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};

        OMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, 1.0, src, 2, 5, NULL, 2, 5, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_zero_destination_stride_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": zero destination stride leaves destination unchanged");
    {
        OMATCOPY_BATCH_STRIDED_TYPE src[10] = {1.0, 2.0, 3.0, 4.0, NAN, 5.0, 6.0, 7.0, 8.0, NAN};
        OMATCOPY_BATCH_STRIDED_TYPE dest[10] = {9.0, 8.0, 7.0, 6.0, NAN, 5.0, 4.0, 3.0, 2.0, NAN};
        OMATCOPY_BATCH_STRIDED_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_STRIDED_FN('R', 'T', 2, 2, 0.5, src, 2, 5, dest, 2, 0, 2);
        assert_buffer_matches(dest, expected, 10, "zero destination stride");
    }
}

static void test_row_major_transpose_with_explicit_source_and_destination_stride_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL
              ": row-major transpose with explicit source and destination stride matches expected values");
    {
        OMATCOPY_BATCH_STRIDED_TYPE src[10] = {1.0, 2.0, 3.0, 4.0, NAN, 5.0, 6.0, 7.0, 8.0, NAN};
        OMATCOPY_BATCH_STRIDED_TYPE dest[10] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY_BATCH_STRIDED_TYPE expected[10] = {0.5, 1.5, 1.0, 2.0, NAN, 2.5, 3.5, 3.0, 4.0, NAN};

        OMATCOPY_BATCH_STRIDED_FN('R', 'T', 2, 2, 0.5, src, 2, 5, dest, 2, 5, 2);
        assert_buffer_matches(dest, expected, 10, "row-major explicit stride");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_zero_destination_stride_leaves_destination_unchanged();
    test_row_major_transpose_with_explicit_source_and_destination_stride_matches_expected_values();
    print_test_summary(OMATCOPY_BATCH_STRIDED_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
