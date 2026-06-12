#ifndef OMATCOPY_BATCH_FN
#error OMATCOPY_BATCH_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_LABEL
#error OMATCOPY_BATCH_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_TYPE
#error OMATCOPY_BATCH_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_ASSERT_EQ
#error OMATCOPY_BATCH_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const OMATCOPY_BATCH_TYPE *actual, const OMATCOPY_BATCH_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            OMATCOPY_BATCH_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_batch_quick_return_leaves_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_BATCH_LABEL " basic");
    TEST_CASE(OMATCOPY_BATCH_LABEL ": zero batch quick return leaves nan destination unchanged");
    {
        OMATCOPY_BATCH_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};
        OMATCOPY_BATCH_TYPE dest[4] = {NAN, NAN, NAN, NAN};
        OMATCOPY_BATCH_TYPE expected[4];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_FN('R', 'N', 2, 2, 1.0, src, 2, dest, 2, 0);
        assert_buffer_matches(dest, expected, 4, "zero batch");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL ": null destination is ignored");
    {
        OMATCOPY_BATCH_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};

        OMATCOPY_BATCH_FN('R', 'N', 2, 2, 1.0, src, 2, NULL, 2, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_source_lda_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL ": invalid source lda leaves destination unchanged");
    {
        OMATCOPY_BATCH_TYPE src[8] = {1.0, 2.0, 3.0, 4.0, NAN, 5.0, 6.0, NAN};
        OMATCOPY_BATCH_TYPE dest[8] = {9.0, 8.0, 7.0, 6.0, NAN, 5.0, 4.0, NAN};
        OMATCOPY_BATCH_TYPE expected[8];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_FN('R', 'N', 2, 2, 1.0, src, 0, dest, 2, 2);
        assert_buffer_matches(dest, expected, 8, "invalid source lda");
    }
}

static void test_row_major_transpose_batch_stepping_with_padded_source_layout_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL
              ": row-major transpose batch stepping with padded source layout matches expected values");
    {
        OMATCOPY_BATCH_TYPE src[12] = {1.0, 2.0, NAN, 3.0, 4.0, NAN, 5.0, 6.0, NAN, 7.0, 8.0, NAN};
        OMATCOPY_BATCH_TYPE dest[8] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY_BATCH_TYPE expected[8] = {0.5, 1.5, 1.0, 2.0, 2.5, 3.5, 3.0, 4.0};

        OMATCOPY_BATCH_FN('R', 'T', 2, 2, 0.5, src, 3, dest, 2, 2);
        assert_buffer_matches(dest, expected, 8, "row-major batch stepping");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_source_lda_leaves_destination_unchanged();
    test_row_major_transpose_batch_stepping_with_padded_source_layout_matches_expected_values();
    print_test_summary(OMATCOPY_BATCH_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
