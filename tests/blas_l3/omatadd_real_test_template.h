#ifndef OMATADD_FN
#error OMATADD_FN must be defined before including this template.
#endif

#ifndef OMATADD_LABEL
#error OMATADD_LABEL must be defined before including this template.
#endif

#ifndef OMATADD_TYPE
#error OMATADD_TYPE must be defined before including this template.
#endif

#ifndef OMATADD_ASSERT_EQ
#error OMATADD_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_buffer_matches(const OMATADD_TYPE *actual, const OMATADD_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);

        if (isnan(expected[index])) {
            ASSERT_TRUE(isnan(actual[index]), label);
        } else {
            OMATADD_ASSERT_EQ(actual[index], expected[index], label);
        }
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATADD_LABEL " basic");
    TEST_CASE(OMATADD_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATADD_TYPE a[4] = {1.0, 2.0, 3.0, 4.0};
        OMATADD_TYPE b[4] = {5.0, 6.0, 7.0, 8.0};
        OMATADD_TYPE c[6] = {NAN, NAN, NAN, NAN, NAN, NAN};
        OMATADD_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        OMATADD_FN('R', 'N', 'N', 0, 2, 1.0, a, 2, 1.0, b, 2, c, 3);
        assert_buffer_matches(c, expected, 6, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATADD_LABEL ": null destination is ignored");
    {
        OMATADD_TYPE a[4] = {1.0, 2.0, 3.0, 4.0};
        OMATADD_TYPE b[4] = {5.0, 6.0, 7.0, 8.0};

        OMATADD_FN('R', 'N', 'N', 2, 2, 1.0, a, 2, 1.0, b, 2, NULL, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_destination_ldb_leaves_destination_unchanged(void) {
    TEST_CASE(OMATADD_LABEL ": invalid ldc leaves destination unchanged");
    {
        OMATADD_TYPE a[4] = {1.0, 2.0, 3.0, 4.0};
        OMATADD_TYPE b[4] = {5.0, 6.0, 7.0, 8.0};
        OMATADD_TYPE c[6] = {9.0, 8.0, NAN, 7.0, 6.0, NAN};
        OMATADD_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        OMATADD_FN('R', 'N', 'N', 2, 2, 1.0, a, 2, 1.0, b, 2, c, 0);
        assert_buffer_matches(c, expected, 6, "invalid ldc");
    }
}

static void test_row_major_transpose_with_padding_matches_expected_values(void) {
    TEST_CASE(OMATADD_LABEL ": row-major transpose with padding matches expected values");
    {
        OMATADD_TYPE a[4] = {1.0, 2.0, 3.0, 4.0};
        OMATADD_TYPE b[4] = {5.0, 6.0, 7.0, 8.0};
        OMATADD_TYPE c[6] = {NAN, NAN, NAN, NAN, NAN, NAN};
        OMATADD_TYPE expected[6] = {-3.0, 0.0, NAN, -3.0, 0.0, NAN};

        OMATADD_FN('R', 'T', 'N', 2, 2, 2.0, a, 2, -1.0, b, 2, c, 3);
        assert_buffer_matches(c, expected, 6, "row-major transpose padded");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_destination_ldb_leaves_destination_unchanged();
    test_row_major_transpose_with_padding_matches_expected_values();
    print_test_summary(OMATADD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
