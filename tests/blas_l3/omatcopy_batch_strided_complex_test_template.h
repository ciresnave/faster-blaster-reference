#ifndef OMATCOPY_BATCH_STRIDED_FN
#error OMATCOPY_BATCH_STRIDED_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_LABEL
#error OMATCOPY_BATCH_STRIDED_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE
#error OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_MAKE
#error OMATCOPY_BATCH_STRIDED_MAKE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_REAL_PART
#error OMATCOPY_BATCH_STRIDED_REAL_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_IMAG_PART
#error OMATCOPY_BATCH_STRIDED_IMAG_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_STRIDED_ASSERT_PART
#error OMATCOPY_BATCH_STRIDED_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE actual,
                                 OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(OMATCOPY_BATCH_STRIDED_REAL_PART(expected));
    const int expected_imag_nan = isnan(OMATCOPY_BATCH_STRIDED_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(OMATCOPY_BATCH_STRIDED_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(OMATCOPY_BATCH_STRIDED_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    OMATCOPY_BATCH_STRIDED_ASSERT_PART(OMATCOPY_BATCH_STRIDED_REAL_PART(actual),
                                       OMATCOPY_BATCH_STRIDED_REAL_PART(expected), real_label);
    OMATCOPY_BATCH_STRIDED_ASSERT_PART(OMATCOPY_BATCH_STRIDED_IMAG_PART(actual),
                                       OMATCOPY_BATCH_STRIDED_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE *actual,
                                  const OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE *expected, int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_batch_quick_return_leaves_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_BATCH_STRIDED_LABEL " basic");
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": zero batch quick return leaves nan destination unchanged");
    {
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE src[4] = {
            OMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0), OMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            OMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), OMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE dest[5] = {
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[5];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, OMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), src, 2, 5, dest, 2, 5, 0);
        assert_buffer_matches(dest, expected, 5, "zero batch");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": null destination is ignored");
    {
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE src[4] = {
            OMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0), OMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            OMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), OMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5)};

        OMATCOPY_BATCH_STRIDED_FN('R', 'N', 2, 2, OMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), src, 2, 5, NULL, 2, 5, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_zero_source_stride_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL ": zero source stride leaves destination unchanged");
    {
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE src[10] = {
            OMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0),  OMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            OMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), OMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),  OMATCOPY_BATCH_STRIDED_MAKE(2.0, 1.0),
            OMATCOPY_BATCH_STRIDED_MAKE(0.5, -3.0), OMATCOPY_BATCH_STRIDED_MAKE(-4.0, 2.0),
            OMATCOPY_BATCH_STRIDED_MAKE(1.5, 0.25), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE dest[10] = {
            OMATCOPY_BATCH_STRIDED_MAKE(9.0, -1.0), OMATCOPY_BATCH_STRIDED_MAKE(8.0, -2.0),
            OMATCOPY_BATCH_STRIDED_MAKE(7.0, -3.0), OMATCOPY_BATCH_STRIDED_MAKE(6.0, -4.0),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),  OMATCOPY_BATCH_STRIDED_MAKE(5.0, -5.0),
            OMATCOPY_BATCH_STRIDED_MAKE(4.0, -6.0), OMATCOPY_BATCH_STRIDED_MAKE(3.0, -7.0),
            OMATCOPY_BATCH_STRIDED_MAKE(2.0, -8.0), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[10];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_STRIDED_FN('R', 'C', 2, 2, OMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), src, 2, 0, dest, 2, 5, 2);
        assert_buffer_matches(dest, expected, 10, "zero source stride");
    }
}

static void test_row_major_conjugate_with_explicit_source_and_destination_stride_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_BATCH_STRIDED_LABEL
              ": row-major conjugate with explicit source and destination stride matches expected values");
    {
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE src[10] = {
            OMATCOPY_BATCH_STRIDED_MAKE(1.0, 2.0),  OMATCOPY_BATCH_STRIDED_MAKE(3.0, -4.0),
            OMATCOPY_BATCH_STRIDED_MAKE(-2.0, 0.5), OMATCOPY_BATCH_STRIDED_MAKE(0.25, -1.5),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),  OMATCOPY_BATCH_STRIDED_MAKE(2.0, 1.0),
            OMATCOPY_BATCH_STRIDED_MAKE(0.5, -3.0), OMATCOPY_BATCH_STRIDED_MAKE(-4.0, 2.0),
            OMATCOPY_BATCH_STRIDED_MAKE(1.5, 0.25), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE dest[10] = {
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE expected[10] = {
            OMATCOPY_BATCH_STRIDED_MAKE(1.0, -2.0),  OMATCOPY_BATCH_STRIDED_MAKE(-2.0, -0.5),
            OMATCOPY_BATCH_STRIDED_MAKE(3.0, 4.0),   OMATCOPY_BATCH_STRIDED_MAKE(0.25, 1.5),
            OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN),   OMATCOPY_BATCH_STRIDED_MAKE(2.0, -1.0),
            OMATCOPY_BATCH_STRIDED_MAKE(-4.0, -2.0), OMATCOPY_BATCH_STRIDED_MAKE(0.5, 3.0),
            OMATCOPY_BATCH_STRIDED_MAKE(1.5, -0.25), OMATCOPY_BATCH_STRIDED_MAKE(NAN, NAN)};

        OMATCOPY_BATCH_STRIDED_FN('R', 'C', 2, 2, OMATCOPY_BATCH_STRIDED_MAKE(1.0, 0.0), src, 2, 5, dest, 2, 5, 2);
        assert_buffer_matches(dest, expected, 10, "row-major explicit stride");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_zero_source_stride_leaves_destination_unchanged();
    test_row_major_conjugate_with_explicit_source_and_destination_stride_matches_expected_values();
    print_test_summary(OMATCOPY_BATCH_STRIDED_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
