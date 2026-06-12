#ifndef OMATADD_FN
#error OMATADD_FN must be defined before including this template.
#endif

#ifndef OMATADD_LABEL
#error OMATADD_LABEL must be defined before including this template.
#endif

#ifndef OMATADD_COMPLEX_TYPE
#error OMATADD_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef OMATADD_MAKE
#error OMATADD_MAKE must be defined before including this template.
#endif

#ifndef OMATADD_REAL_PART
#error OMATADD_REAL_PART must be defined before including this template.
#endif

#ifndef OMATADD_IMAG_PART
#error OMATADD_IMAG_PART must be defined before including this template.
#endif

#ifndef OMATADD_ASSERT_PART
#error OMATADD_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(OMATADD_COMPLEX_TYPE actual, OMATADD_COMPLEX_TYPE expected, const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(OMATADD_REAL_PART(expected));
    const int expected_imag_nan = isnan(OMATADD_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(OMATADD_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(OMATADD_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    OMATADD_ASSERT_PART(OMATADD_REAL_PART(actual), OMATADD_REAL_PART(expected), real_label);
    OMATADD_ASSERT_PART(OMATADD_IMAG_PART(actual), OMATADD_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const OMATADD_COMPLEX_TYPE *actual, const OMATADD_COMPLEX_TYPE *expected, int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_rows_leave_nan_destination_unchanged(void) {
    TEST_SUITE(OMATADD_LABEL " basic");
    TEST_CASE(OMATADD_LABEL ": zero rows quick return leaves NAN destination unchanged");
    {
        OMATADD_COMPLEX_TYPE a[4] = {OMATADD_MAKE(1.0, 2.0), OMATADD_MAKE(3.0, -4.0), OMATADD_MAKE(-2.0, 0.5),
                                     OMATADD_MAKE(0.25, -1.5)};
        OMATADD_COMPLEX_TYPE b[4] = {OMATADD_MAKE(0.5, 0.5), OMATADD_MAKE(1.0, -1.0), OMATADD_MAKE(-1.0, 2.0),
                                     OMATADD_MAKE(2.0, 0.0)};
        OMATADD_COMPLEX_TYPE c[6] = {OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN),
                                     OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN)};
        OMATADD_COMPLEX_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        OMATADD_FN('R', 'N', 'N', 0, 2, OMATADD_MAKE(1.0, 0.0), a, 2, OMATADD_MAKE(1.0, 0.0), b, 2, c, 3);
        assert_buffer_matches(c, expected, 6, "zero rows");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATADD_LABEL ": null destination is ignored");
    {
        OMATADD_COMPLEX_TYPE a[4] = {OMATADD_MAKE(1.0, 2.0), OMATADD_MAKE(3.0, -4.0), OMATADD_MAKE(-2.0, 0.5),
                                     OMATADD_MAKE(0.25, -1.5)};
        OMATADD_COMPLEX_TYPE b[4] = {OMATADD_MAKE(0.5, 0.5), OMATADD_MAKE(1.0, -1.0), OMATADD_MAKE(-1.0, 2.0),
                                     OMATADD_MAKE(2.0, 0.0)};

        OMATADD_FN('R', 'N', 'N', 2, 2, OMATADD_MAKE(1.0, 0.0), a, 2, OMATADD_MAKE(1.0, 0.0), b, 2, NULL, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_rhs_ldb_leaves_destination_unchanged(void) {
    TEST_CASE(OMATADD_LABEL ": invalid rhs ldb leaves destination unchanged");
    {
        OMATADD_COMPLEX_TYPE a[4] = {OMATADD_MAKE(1.0, 2.0), OMATADD_MAKE(3.0, -4.0), OMATADD_MAKE(-2.0, 0.5),
                                     OMATADD_MAKE(0.25, -1.5)};
        OMATADD_COMPLEX_TYPE b[4] = {OMATADD_MAKE(0.5, 0.5), OMATADD_MAKE(1.0, -1.0), OMATADD_MAKE(-1.0, 2.0),
                                     OMATADD_MAKE(2.0, 0.0)};
        OMATADD_COMPLEX_TYPE c[6] = {OMATADD_MAKE(9.0, -1.0), OMATADD_MAKE(8.0, -2.0), OMATADD_MAKE(NAN, NAN),
                                     OMATADD_MAKE(7.0, -3.0), OMATADD_MAKE(6.0, -4.0), OMATADD_MAKE(NAN, NAN)};
        OMATADD_COMPLEX_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        OMATADD_FN('R', 'N', 'N', 2, 2, OMATADD_MAKE(1.0, 0.0), a, 2, OMATADD_MAKE(1.0, 0.0), b, 0, c, 3);
        assert_buffer_matches(c, expected, 6, "invalid rhs ldb");
    }
}

static void test_row_major_conjugate_transpose_with_padding_matches_expected_values(void) {
    TEST_CASE(OMATADD_LABEL ": row-major conjugate-transpose with padding matches expected values");
    {
        OMATADD_COMPLEX_TYPE a[4] = {OMATADD_MAKE(1.0, 2.0), OMATADD_MAKE(3.0, -4.0), OMATADD_MAKE(-2.0, 0.5),
                                     OMATADD_MAKE(0.25, -1.5)};
        OMATADD_COMPLEX_TYPE b[4] = {OMATADD_MAKE(0.5, 0.5), OMATADD_MAKE(1.0, -1.0), OMATADD_MAKE(-1.0, 2.0),
                                     OMATADD_MAKE(2.0, 0.0)};
        OMATADD_COMPLEX_TYPE c[6] = {OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN),
                                     OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN), OMATADD_MAKE(NAN, NAN)};
        OMATADD_COMPLEX_TYPE expected[6] = {OMATADD_MAKE(1.5, -1.5), OMATADD_MAKE(-1.0, -1.5), OMATADD_MAKE(NAN, NAN),
                                            OMATADD_MAKE(2.0, 6.0),  OMATADD_MAKE(2.25, 1.5),  OMATADD_MAKE(NAN, NAN)};

        OMATADD_FN('R', 'C', 'N', 2, 2, OMATADD_MAKE(1.0, 0.0), a, 2, OMATADD_MAKE(1.0, 0.0), b, 2, c, 3);
        assert_buffer_matches(c, expected, 6, "row-major conjugate transpose padded");
    }
}

int main(void) {
    srand(42);
    test_zero_rows_leave_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_rhs_ldb_leaves_destination_unchanged();
    test_row_major_conjugate_transpose_with_padding_matches_expected_values();
    print_test_summary(OMATADD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
