#ifndef IMATCOPY_BATCH_STRIDED_FN
#error IMATCOPY_BATCH_STRIDED_FN must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_LABEL
#error IMATCOPY_BATCH_STRIDED_LABEL must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE
#error IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_MAKE
#error IMATCOPY_BATCH_STRIDED_MAKE must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_REAL_PART
#error IMATCOPY_BATCH_STRIDED_REAL_PART must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_IMAG_PART
#error IMATCOPY_BATCH_STRIDED_IMAG_PART must be defined before including this template.
#endif

#ifndef IMATCOPY_BATCH_STRIDED_ASSERT_PART
#error IMATCOPY_BATCH_STRIDED_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE actual,
                                 IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(IMATCOPY_BATCH_STRIDED_REAL_PART(expected));
    const int expected_imag_nan = isnan(IMATCOPY_BATCH_STRIDED_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(IMATCOPY_BATCH_STRIDED_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(IMATCOPY_BATCH_STRIDED_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    IMATCOPY_BATCH_STRIDED_ASSERT_PART(IMATCOPY_BATCH_STRIDED_REAL_PART(actual),
                                       IMATCOPY_BATCH_STRIDED_REAL_PART(expected), real_label);
    IMATCOPY_BATCH_STRIDED_ASSERT_PART(IMATCOPY_BATCH_STRIDED_IMAG_PART(actual),
                                       IMATCOPY_BATCH_STRIDED_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE *actual,
                                  const IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE *expected, int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_batch_quick_return_leaves_nan_buffer_unchanged(void) {
    TEST_SUITE(IMATCOPY_BATCH_STRIDED_LABEL " basic");
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": zero batch quick return leaves nan buffer unchanged");
    {
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE buffer[5] = {
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[5];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, IMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), buffer, 2, 2, 5, 0);
        assert_buffer_matches(buffer, expected, 5, "zero batch");
    }
}

static void test_null_buffer_is_ignored(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": null buffer is ignored");
    {
        IMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, IMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), NULL, 2, 2, 5, 2);
        ASSERT_TRUE(1, "NULL buffer returns without crashing");
    }
}

static void test_zero_stride_leaves_buffer_unchanged(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": zero stride leaves buffer unchanged");
    {
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE buffer[10] = {
            IMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0),  IMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            IMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), IMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5),
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),  IMATCOPY_BATCH_STRIDED_MAKE(2.0, 1.0),
            IMATCOPY_BATCH_STRIDED_MAKE(0.5, -3.0), IMATCOPY_BATCH_STRIDED_MAKE(-4.0, 2.0),
            IMATCOPY_BATCH_STRIDED_MAKE(1.5, 0.25), IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[10];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_BATCH_STRIDED_FN('R', 'C', 2, 2, IMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), buffer, 2, 2, 0, 2);
        assert_buffer_matches(buffer, expected, 10, "zero stride");
    }
}

static void test_row_major_conjugate_with_explicit_stride_matches_expected_values(void) {
    TEST_CASE(IMATCOPY_BATCH_STRIDED_LABEL ": row-major conjugate with explicit stride matches expected values");
    {
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE buffer[10] = {
            IMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0),  IMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            IMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), IMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5),
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),  IMATCOPY_BATCH_STRIDED_MAKE(2.0, 1.0),
            IMATCOPY_BATCH_STRIDED_MAKE(0.5, -3.0), IMATCOPY_BATCH_STRIDED_MAKE(-4.0, 2.0),
            IMATCOPY_BATCH_STRIDED_MAKE(1.5, 0.25), IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[10] = {
            IMATCOPY_BATCH_STRIDED_MAKE(1.0, -2.0),  IMATCOPY_BATCH_STRIDED_MAKE(-2.0, -0.5),
            IMATCOPY_BATCH_STRIDED_MAKE(3.0, 4.0),   IMATCOPY_BATCH_STRIDED_MAKE(0.25, 1.5),
            IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),   IMATCOPY_BATCH_STRIDED_MAKE(2.0, -1.0),
            IMATCOPY_BATCH_STRIDED_MAKE(-4.0, -2.0), IMATCOPY_BATCH_STRIDED_MAKE(0.5, 3.0),
            IMATCOPY_BATCH_STRIDED_MAKE(1.5, -0.25), IMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};

        IMATCOPY_BATCH_STRIDED_FN('R', 'C', 2, 2, IMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), buffer, 2, 2, 5, 2);
        assert_buffer_matches(buffer, expected, 10, "row-major explicit stride");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_buffer_unchanged();
    test_null_buffer_is_ignored();
    test_zero_stride_leaves_buffer_unchanged();
    test_row_major_conjugate_with_explicit_stride_matches_expected_values();
    print_test_summary(IMATCOPY_BATCH_STRIDED_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
