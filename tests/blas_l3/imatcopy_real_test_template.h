#ifndef IMATCOPY_FN
#error IMATCOPY_FN must be defined before including this template.
#endif

#ifndef IMATCOPY_LABEL
#error IMATCOPY_LABEL must be defined before including this template.
#endif

#ifndef IMATCOPY_TYPE
#error IMATCOPY_TYPE must be defined before including this template.
#endif

#ifndef IMATCOPY_ASSERT_EQ
#error IMATCOPY_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const IMATCOPY_TYPE *actual, const IMATCOPY_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);

        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            IMATCOPY_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_nonpositive_rows_leave_nan_buffer_unchanged(void) {
    TEST_SUITE(IMATCOPY_LABEL " basic");
    TEST_CASE(IMATCOPY_LABEL ": nonpositive rows quick return leaves NAN buffer unchanged");
    {
        IMATCOPY_TYPE buffer[4] = {NAN, NAN, NAN, NAN};
        IMATCOPY_TYPE expected[4];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_FN('R', 'N', 0, 2, 2.0, buffer, 2, 2);
        assert_buffer_matches(buffer, expected, 4, "nonpositive rows");
    }
}

static void test_null_buffer_is_ignored(void) {
    TEST_CASE(IMATCOPY_LABEL ": null buffer is ignored");
    {
        IMATCOPY_FN('R', 'N', 2, 2, 1.0, NULL, 2, 2);
        ASSERT_TRUE(1, "NULL buffer returns without crashing");
    }
}

static void test_invalid_destination_ld_leaves_buffer_unchanged(void) {
    TEST_CASE(IMATCOPY_LABEL ": invalid destination ld leaves buffer unchanged");
    {
        IMATCOPY_TYPE buffer[4] = {1.0, 2.0, 3.0, 4.0};
        IMATCOPY_TYPE expected[4];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_FN('R', 'T', 2, 2, 2.0, buffer, 2, 0);
        assert_buffer_matches(buffer, expected, 4, "invalid destination ld");
    }
}

static void test_row_major_transpose_matches_expected_values(void) {
    TEST_CASE(IMATCOPY_LABEL ": row-major transpose matches expected values");
    {
        IMATCOPY_TYPE buffer[4] = {1.0, 2.0, 3.0, 4.0};
        IMATCOPY_TYPE expected[4] = {2.0, 6.0, 4.0, 8.0};

        IMATCOPY_FN('R', 'T', 2, 2, 2.0, buffer, 2, 2);
        assert_buffer_matches(buffer, expected, 4, "row-major transpose");
    }
}

int main(void) {
    srand(42);
    test_nonpositive_rows_leave_nan_buffer_unchanged();
    test_null_buffer_is_ignored();
    test_invalid_destination_ld_leaves_buffer_unchanged();
    test_row_major_transpose_matches_expected_values();
    print_test_summary(IMATCOPY_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
