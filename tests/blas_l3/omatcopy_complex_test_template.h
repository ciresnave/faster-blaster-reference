#ifndef OMATCOPY_FN
#error OMATCOPY_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_LABEL
#error OMATCOPY_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_COMPLEX_TYPE
#error OMATCOPY_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_MAKE
#error OMATCOPY_MAKE must be defined before including this template.
#endif

#ifndef OMATCOPY_REAL_PART
#error OMATCOPY_REAL_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_IMAG_PART
#error OMATCOPY_IMAG_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_ASSERT_PART
#error OMATCOPY_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(OMATCOPY_COMPLEX_TYPE actual, OMATCOPY_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(OMATCOPY_REAL_PART(expected));
    const int expected_imag_nan = isnan(OMATCOPY_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(OMATCOPY_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(OMATCOPY_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    OMATCOPY_ASSERT_PART(OMATCOPY_REAL_PART(actual), OMATCOPY_REAL_PART(expected), real_label);
    OMATCOPY_ASSERT_PART(OMATCOPY_IMAG_PART(actual), OMATCOPY_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const OMATCOPY_COMPLEX_TYPE *actual, const OMATCOPY_COMPLEX_TYPE *expected,
                                  int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_LABEL " basic");
    TEST_CASE(OMATCOPY_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATCOPY_COMPLEX_TYPE src[4] = {OMATCOPY_MAKE(1.0, 2.0), OMATCOPY_MAKE(3.0, -4.0), OMATCOPY_MAKE(-2.0, 0.5),
                                        OMATCOPY_MAKE(0.25, -1.5)};
        OMATCOPY_COMPLEX_TYPE dest[6] = {OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN),
                                         OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN)};
        OMATCOPY_COMPLEX_TYPE expected[6];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_FN('R', 'N', 0, 2, OMATCOPY_MAKE(1.0, 0.0), src, 2, dest, 3);
        assert_buffer_matches(dest, expected, 6, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_LABEL ": null destination is ignored");
    {
        OMATCOPY_COMPLEX_TYPE src[4] = {OMATCOPY_MAKE(1.0, 2.0), OMATCOPY_MAKE(3.0, -4.0), OMATCOPY_MAKE(-2.0, 0.5),
                                        OMATCOPY_MAKE(0.25, -1.5)};

        OMATCOPY_FN('R', 'N', 2, 2, OMATCOPY_MAKE(1.0, 0.0), src, 2, NULL, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_destination_ldb_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_LABEL ": invalid destination ldb leaves destination unchanged");
    {
        OMATCOPY_COMPLEX_TYPE src[4] = {OMATCOPY_MAKE(1.0, 2.0), OMATCOPY_MAKE(3.0, -4.0), OMATCOPY_MAKE(-2.0, 0.5),
                                        OMATCOPY_MAKE(0.25, -1.5)};
        OMATCOPY_COMPLEX_TYPE dest[6] = {OMATCOPY_MAKE(9.0, -1.0), OMATCOPY_MAKE(8.0, -2.0), OMATCOPY_MAKE(NAN, NAN),
                                         OMATCOPY_MAKE(7.0, -3.0), OMATCOPY_MAKE(6.0, -4.0), OMATCOPY_MAKE(NAN, NAN)};
        OMATCOPY_COMPLEX_TYPE expected[6];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_FN('R', 'C', 2, 2, OMATCOPY_MAKE(1.0, 0.0), src, 2, dest, 0);
        assert_buffer_matches(dest, expected, 6, "invalid destination ldb");
    }
}

static void test_row_major_conjugate_transpose_with_padding_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_LABEL ": row-major conjugate-transpose with padding matches expected values");
    {
        OMATCOPY_COMPLEX_TYPE src[4] = {OMATCOPY_MAKE(1.0, 2.0), OMATCOPY_MAKE(3.0, -4.0), OMATCOPY_MAKE(-2.0, 0.5),
                                        OMATCOPY_MAKE(0.25, -1.5)};
        OMATCOPY_COMPLEX_TYPE dest[6] = {OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN),
                                         OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN), OMATCOPY_MAKE(NAN, NAN)};
        OMATCOPY_COMPLEX_TYPE expected[6] = {OMATCOPY_MAKE(1.0, -2.0), OMATCOPY_MAKE(-2.0, -0.5),
                                             OMATCOPY_MAKE(NAN, NAN),  OMATCOPY_MAKE(3.0, 4.0),
                                             OMATCOPY_MAKE(0.25, 1.5), OMATCOPY_MAKE(NAN, NAN)};

        OMATCOPY_FN('R', 'C', 2, 2, OMATCOPY_MAKE(1.0, 0.0), src, 2, dest, 3);
        assert_buffer_matches(dest, expected, 6, "row-major conjugate transpose padded");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_destination_ldb_leaves_destination_unchanged();
    test_row_major_conjugate_transpose_with_padding_matches_expected_values();
    print_test_summary(OMATCOPY_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
