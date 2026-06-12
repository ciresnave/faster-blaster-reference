#ifndef OMATCOPY_FN
#error OMATCOPY_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_LABEL
#error OMATCOPY_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_TYPE
#error OMATCOPY_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_ASSERT_EQ
#error OMATCOPY_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const OMATCOPY_TYPE *actual, const OMATCOPY_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);

        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            OMATCOPY_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_LABEL " basic");
    TEST_CASE(OMATCOPY_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATCOPY_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};
        OMATCOPY_TYPE dest[6] = {NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY_TYPE expected[6];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_FN('R', 'N', 0, 2, 1.0, src, 2, dest, 3);
        assert_buffer_matches(dest, expected, 6, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_LABEL ": null destination is ignored");
    {
        OMATCOPY_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};

        OMATCOPY_FN('R', 'N', 2, 2, 1.0, src, 2, NULL, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_source_lda_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_LABEL ": invalid source lda leaves destination unchanged");
    {
        OMATCOPY_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};
        OMATCOPY_TYPE dest[6] = {9.0, 8.0, NAN, 7.0, 6.0, NAN};
        OMATCOPY_TYPE expected[6];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_FN('R', 'T', 2, 2, 0.5, src, 0, dest, 3);
        assert_buffer_matches(dest, expected, 6, "invalid source lda");
    }
}

static void test_row_major_transpose_with_padding_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_LABEL ": row-major transpose with padding matches expected values");
    {
        OMATCOPY_TYPE src[4] = {1.0, 2.0, 3.0, 4.0};
        OMATCOPY_TYPE dest[6] = {NAN, NAN, NAN, NAN, NAN, NAN};
        OMATCOPY_TYPE expected[6] = {0.5, 1.5, NAN, 1.0, 2.0, NAN};

        OMATCOPY_FN('R', 'T', 2, 2, 0.5, src, 2, dest, 3);
        assert_buffer_matches(dest, expected, 6, "row-major transpose padded");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_source_lda_leaves_destination_unchanged();
    test_row_major_transpose_with_padding_matches_expected_values();
    print_test_summary(OMATCOPY_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
