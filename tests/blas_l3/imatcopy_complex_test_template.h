#ifndef IMATCOPY_FN
#error IMATCOPY_FN must be defined before including this template.
#endif

#ifndef IMATCOPY_LABEL
#error IMATCOPY_LABEL must be defined before including this template.
#endif

#ifndef IMATCOPY_COMPLEX_TYPE
#error IMATCOPY_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef IMATCOPY_MAKE
#error IMATCOPY_MAKE must be defined before including this template.
#endif

#ifndef IMATCOPY_REAL_PART
#error IMATCOPY_REAL_PART must be defined before including this template.
#endif

#ifndef IMATCOPY_IMAG_PART
#error IMATCOPY_IMAG_PART must be defined before including this template.
#endif

#ifndef IMATCOPY_ASSERT_PART
#error IMATCOPY_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(IMATCOPY_COMPLEX_TYPE actual, IMATCOPY_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(IMATCOPY_REAL_PART(expected));
    const int expected_imag_nan = isnan(IMATCOPY_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(IMATCOPY_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(IMATCOPY_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    IMATCOPY_ASSERT_PART(IMATCOPY_REAL_PART(actual), IMATCOPY_REAL_PART(expected), real_label);
    IMATCOPY_ASSERT_PART(IMATCOPY_IMAG_PART(actual), IMATCOPY_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const IMATCOPY_COMPLEX_TYPE *actual, const IMATCOPY_COMPLEX_TYPE *expected,
                                  int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_nonpositive_rows_leave_nan_buffer_unchanged(void) {
    TEST_SUITE(IMATCOPY_LABEL " basic");
    TEST_CASE(IMATCOPY_LABEL ": nonpositive rows quick return leaves NAN buffer unchanged");
    {
        IMATCOPY_COMPLEX_TYPE buffer[4] = {IMATCOPY_MAKE(NAN, NAN), IMATCOPY_MAKE(NAN, NAN), IMATCOPY_MAKE(NAN, NAN),
                                           IMATCOPY_MAKE(NAN, NAN)};
        IMATCOPY_COMPLEX_TYPE expected[4];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_FN('R', 'N', 0, 2, IMATCOPY_MAKE(2.0, 0.0), buffer, 2, 2);
        assert_buffer_matches(buffer, expected, 4, "nonpositive rows");
    }
}

static void test_null_buffer_is_ignored(void) {
    TEST_CASE(IMATCOPY_LABEL ": null buffer is ignored");
    {
        IMATCOPY_FN('R', 'N', 2, 2, IMATCOPY_MAKE(1.0, 0.0), NULL, 2, 2);
        ASSERT_TRUE(1, "NULL buffer returns without crashing");
    }
}

static void test_invalid_source_ld_leaves_buffer_unchanged(void) {
    TEST_CASE(IMATCOPY_LABEL ": invalid source ld leaves buffer unchanged");
    {
        IMATCOPY_COMPLEX_TYPE buffer[4] = {IMATCOPY_MAKE(1.0, 2.0), IMATCOPY_MAKE(3.0, -4.0), IMATCOPY_MAKE(-2.0, 0.5),
                                           IMATCOPY_MAKE(0.25, -1.5)};
        IMATCOPY_COMPLEX_TYPE expected[4];

        memcpy(expected, buffer, sizeof(buffer));
        IMATCOPY_FN('R', 'C', 2, 2, IMATCOPY_MAKE(1.0, 0.0), buffer, 0, 2);
        assert_buffer_matches(buffer, expected, 4, "invalid source ld");
    }
}

static void test_row_major_conjugate_transpose_matches_expected_values(void) {
    TEST_CASE(IMATCOPY_LABEL ": row-major conjugate-transpose matches expected values");
    {
        IMATCOPY_COMPLEX_TYPE buffer[4] = {IMATCOPY_MAKE(1.0, 2.0), IMATCOPY_MAKE(3.0, -4.0), IMATCOPY_MAKE(-2.0, 0.5),
                                           IMATCOPY_MAKE(0.25, -1.5)};
        IMATCOPY_COMPLEX_TYPE expected[4] = {IMATCOPY_MAKE(1.0, -2.0), IMATCOPY_MAKE(-2.0, -0.5),
                                             IMATCOPY_MAKE(3.0, 4.0), IMATCOPY_MAKE(0.25, 1.5)};

        IMATCOPY_FN('R', 'C', 2, 2, IMATCOPY_MAKE(1.0, 0.0), buffer, 2, 2);
        assert_buffer_matches(buffer, expected, 4, "row-major conjugate transpose");
    }
}

int main(void) {
    srand(42);
    test_nonpositive_rows_leave_nan_buffer_unchanged();
    test_null_buffer_is_ignored();
    test_invalid_source_ld_leaves_buffer_unchanged();
    test_row_major_conjugate_transpose_matches_expected_values();
    print_test_summary(IMATCOPY_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
