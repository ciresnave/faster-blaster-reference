#ifndef OMATCOPY2_FN
#error OMATCOPY2_FN must be defined before including this template.
#endif

#ifndef OMATCOPY2_LABEL
#error OMATCOPY2_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY2_COMPLEX_TYPE
#error OMATCOPY2_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY2_MAKE
#error OMATCOPY2_MAKE must be defined before including this template.
#endif

#ifndef OMATCOPY2_REAL_PART
#error OMATCOPY2_REAL_PART must be defined before including this template.
#endif

#ifndef OMATCOPY2_IMAG_PART
#error OMATCOPY2_IMAG_PART must be defined before including this template.
#endif

#ifndef OMATCOPY2_ASSERT_PART
#error OMATCOPY2_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(OMATCOPY2_COMPLEX_TYPE actual, OMATCOPY2_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(OMATCOPY2_REAL_PART(expected));
    const int expected_imag_nan = isnan(OMATCOPY2_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(OMATCOPY2_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(OMATCOPY2_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    OMATCOPY2_ASSERT_PART(OMATCOPY2_REAL_PART(actual), OMATCOPY2_REAL_PART(expected), real_label);
    OMATCOPY2_ASSERT_PART(OMATCOPY2_IMAG_PART(actual), OMATCOPY2_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const OMATCOPY2_COMPLEX_TYPE *actual, const OMATCOPY2_COMPLEX_TYPE *expected,
                                  int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY2_LABEL " basic");
    TEST_CASE(OMATCOPY2_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATCOPY2_COMPLEX_TYPE src[8] = {
            OMATCOPY2_MAKE(1.0, 2.0),  OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(3.0, -4.0),  OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(-2.0, 0.5), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(0.25, -1.5), OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE dest[10] = {OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY2_FN('R', 'N', 0, 2, OMATCOPY2_MAKE(1.0, 0.0), src, 2, 2, dest, 3, 2);
        assert_buffer_matches(dest, expected, 10, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY2_LABEL ": null destination is ignored");
    {
        OMATCOPY2_COMPLEX_TYPE src[8] = {
            OMATCOPY2_MAKE(1.0, 2.0),  OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(3.0, -4.0),  OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(-2.0, 0.5), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(0.25, -1.5), OMATCOPY2_MAKE(NAN, NAN)};

        OMATCOPY2_FN('R', 'N', 2, 2, OMATCOPY2_MAKE(1.0, 0.0), src, 2, 2, NULL, 2, 1);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_zero_source_stride_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY2_LABEL ": zero source stride leaves destination unchanged");
    {
        OMATCOPY2_COMPLEX_TYPE src[8] = {
            OMATCOPY2_MAKE(1.0, 2.0),  OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(3.0, -4.0),  OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(-2.0, 0.5), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(0.25, -1.5), OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE dest[10] = {
            OMATCOPY2_MAKE(9.0, -1.0), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(8.0, -2.0), OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(7.0, -3.0), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(6.0, -4.0), OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(5.0, -5.0), OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY2_FN('R', 'N', 2, 2, OMATCOPY2_MAKE(1.0, 0.0), src, 2, 0, dest, 3, 2);
        assert_buffer_matches(dest, expected, 10, "zero source stride");
    }
}

static void test_row_major_conjugate_transpose_with_source_and_destination_stride_matches_expected_values(void) {
    TEST_CASE(OMATCOPY2_LABEL
              ": row-major conjugate-transpose with source and destination stride matches expected values");
    {
        OMATCOPY2_COMPLEX_TYPE src[8] = {
            OMATCOPY2_MAKE(1.0, 2.0),  OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(3.0, -4.0),  OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(-2.0, 0.5), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(0.25, -1.5), OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE dest[10] = {OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(NAN, NAN),
                                           OMATCOPY2_MAKE(NAN, NAN)};
        OMATCOPY2_COMPLEX_TYPE expected[10] = {
            OMATCOPY2_MAKE(1.0, -2.0), OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(-2.0, -0.5), OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(NAN, NAN),  OMATCOPY2_MAKE(NAN, NAN), OMATCOPY2_MAKE(3.0, 4.0),   OMATCOPY2_MAKE(NAN, NAN),
            OMATCOPY2_MAKE(0.25, 1.5), OMATCOPY2_MAKE(NAN, NAN)};

        OMATCOPY2_FN('R', 'C', 2, 2, OMATCOPY2_MAKE(1.0, 0.0), src, 2, 2, dest, 3, 2);
        assert_buffer_matches(dest, expected, 10, "row-major conjugate transpose strided");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_zero_source_stride_leaves_destination_unchanged();
    test_row_major_conjugate_transpose_with_source_and_destination_stride_matches_expected_values();
    print_test_summary(OMATCOPY2_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
