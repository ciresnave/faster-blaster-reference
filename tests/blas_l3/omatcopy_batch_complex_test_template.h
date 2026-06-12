#ifndef OMATCOPY_BATCH_FN
#error OMATCOPY_BATCH_FN must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_LABEL
#error OMATCOPY_BATCH_LABEL must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_COMPLEX_TYPE
#error OMATCOPY_BATCH_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_MAKE
#error OMATCOPY_BATCH_MAKE must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_REAL_PART
#error OMATCOPY_BATCH_REAL_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_IMAG_PART
#error OMATCOPY_BATCH_IMAG_PART must be defined before including this template.
#endif

#ifndef OMATCOPY_BATCH_ASSERT_PART
#error OMATCOPY_BATCH_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static void assert_complex_close(OMATCOPY_BATCH_COMPLEX_TYPE actual, OMATCOPY_BATCH_COMPLEX_TYPE expected,
                                 const char *label) {
    char real_label[96];
    char imag_label[96];
    const int expected_real_nan = isnan(OMATCOPY_BATCH_REAL_PART(expected));
    const int expected_imag_nan = isnan(OMATCOPY_BATCH_IMAG_PART(expected));

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);

    if (expected_real_nan || expected_imag_nan) {
        ASSERT_TRUE(isnan(OMATCOPY_BATCH_REAL_PART(actual)) == expected_real_nan, real_label);
        ASSERT_TRUE(isnan(OMATCOPY_BATCH_IMAG_PART(actual)) == expected_imag_nan, imag_label);
        return;
    }

    OMATCOPY_BATCH_ASSERT_PART(OMATCOPY_BATCH_REAL_PART(actual), OMATCOPY_BATCH_REAL_PART(expected), real_label);
    OMATCOPY_BATCH_ASSERT_PART(OMATCOPY_BATCH_IMAG_PART(actual), OMATCOPY_BATCH_IMAG_PART(expected), imag_label);
}

static void assert_buffer_matches(const OMATCOPY_BATCH_COMPLEX_TYPE *actual,
                                  const OMATCOPY_BATCH_COMPLEX_TYPE *expected, int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close(actual[index], expected[index], label);
    }
}

static void test_zero_batch_quick_return_leaves_nan_destination_unchanged(void) {
    TEST_SUITE(OMATCOPY_BATCH_LABEL " basic");
    TEST_CASE(OMATCOPY_BATCH_LABEL ": zero batch quick return leaves nan destination unchanged");
    {
        OMATCOPY_BATCH_COMPLEX_TYPE src[4] = {OMATCOPY_BATCH_MAKE(1.0, 2.0), OMATCOPY_BATCH_MAKE(3.0, -4.0),
                                              OMATCOPY_BATCH_MAKE(-2.0, 0.5), OMATCOPY_BATCH_MAKE(0.25, -1.5)};
        OMATCOPY_BATCH_COMPLEX_TYPE dest[4] = {OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN),
                                               OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_COMPLEX_TYPE expected[4];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_FN('R', 'N', 2, 2, OMATCOPY_BATCH_MAKE(1.0, 0.0), src, 2, dest, 2, 0);
        assert_buffer_matches(dest, expected, 4, "zero batch");
    }
}

static void test_null_destination_is_ignored(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL ": null destination is ignored");
    {
        OMATCOPY_BATCH_COMPLEX_TYPE src[4] = {OMATCOPY_BATCH_MAKE(1.0, 2.0), OMATCOPY_BATCH_MAKE(3.0, -4.0),
                                              OMATCOPY_BATCH_MAKE(-2.0, 0.5), OMATCOPY_BATCH_MAKE(0.25, -1.5)};

        OMATCOPY_BATCH_FN('R', 'N', 2, 2, OMATCOPY_BATCH_MAKE(1.0, 0.0), src, 2, NULL, 2, 2);
        ASSERT_TRUE(1, "NULL destination returns without crashing");
    }
}

static void test_invalid_destination_ldb_leaves_destination_unchanged(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL ": invalid destination ldb leaves destination unchanged");
    {
        OMATCOPY_BATCH_COMPLEX_TYPE src[8] = {OMATCOPY_BATCH_MAKE(1.0, 2.0),  OMATCOPY_BATCH_MAKE(3.0, -4.0),
                                              OMATCOPY_BATCH_MAKE(-2.0, 0.5), OMATCOPY_BATCH_MAKE(0.25, -1.5),
                                              OMATCOPY_BATCH_MAKE(NAN, NAN),  OMATCOPY_BATCH_MAKE(2.0, 1.0),
                                              OMATCOPY_BATCH_MAKE(0.5, -3.0), OMATCOPY_BATCH_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_COMPLEX_TYPE dest[8] = {OMATCOPY_BATCH_MAKE(9.0, -1.0), OMATCOPY_BATCH_MAKE(8.0, -2.0),
                                               OMATCOPY_BATCH_MAKE(7.0, -3.0), OMATCOPY_BATCH_MAKE(6.0, -4.0),
                                               OMATCOPY_BATCH_MAKE(NAN, NAN),  OMATCOPY_BATCH_MAKE(5.0, -5.0),
                                               OMATCOPY_BATCH_MAKE(4.0, -6.0), OMATCOPY_BATCH_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_COMPLEX_TYPE expected[8];

        memcpy(expected, dest, sizeof(dest));
        OMATCOPY_BATCH_FN('R', 'C', 2, 2, OMATCOPY_BATCH_MAKE(1.0, 0.0), src, 2, dest, 0, 2);
        assert_buffer_matches(dest, expected, 8, "invalid destination ldb");
    }
}

static void test_row_major_conjugate_batch_stepping_with_padded_source_layout_matches_expected_values(void) {
    TEST_CASE(OMATCOPY_BATCH_LABEL
              ": row-major conjugate batch stepping with padded source layout matches expected values");
    {
        OMATCOPY_BATCH_COMPLEX_TYPE src[12] = {
            OMATCOPY_BATCH_MAKE(1.0, 2.0),  OMATCOPY_BATCH_MAKE(3.0, -4.0),  OMATCOPY_BATCH_MAKE(NAN, NAN),
            OMATCOPY_BATCH_MAKE(-2.0, 0.5), OMATCOPY_BATCH_MAKE(0.25, -1.5), OMATCOPY_BATCH_MAKE(NAN, NAN),
            OMATCOPY_BATCH_MAKE(2.0, 1.0),  OMATCOPY_BATCH_MAKE(0.5, -3.0),  OMATCOPY_BATCH_MAKE(NAN, NAN),
            OMATCOPY_BATCH_MAKE(-4.0, 2.0), OMATCOPY_BATCH_MAKE(1.5, 0.25),  OMATCOPY_BATCH_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_COMPLEX_TYPE dest[8] = {OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN),
                                               OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN),
                                               OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN),
                                               OMATCOPY_BATCH_MAKE(NAN, NAN), OMATCOPY_BATCH_MAKE(NAN, NAN)};
        OMATCOPY_BATCH_COMPLEX_TYPE expected[8] = {OMATCOPY_BATCH_MAKE(1.0, -2.0), OMATCOPY_BATCH_MAKE(-2.0, -0.5),
                                                   OMATCOPY_BATCH_MAKE(3.0, 4.0),  OMATCOPY_BATCH_MAKE(0.25, 1.5),
                                                   OMATCOPY_BATCH_MAKE(2.0, -1.0), OMATCOPY_BATCH_MAKE(-4.0, -2.0),
                                                   OMATCOPY_BATCH_MAKE(0.5, 3.0),  OMATCOPY_BATCH_MAKE(1.5, -0.25)};

        OMATCOPY_BATCH_FN('R', 'C', 2, 2, OMATCOPY_BATCH_MAKE(1.0, 0.0), src, 3, dest, 2, 2);
        assert_buffer_matches(dest, expected, 8, "row-major batch stepping");
    }
}

int main(void) {
    srand(42);
    test_zero_batch_quick_return_leaves_nan_destination_unchanged();
    test_null_destination_is_ignored();
    test_invalid_destination_ldb_leaves_destination_unchanged();
    test_row_major_conjugate_batch_stepping_with_padded_source_layout_matches_expected_values();
    print_test_summary(OMATCOPY_BATCH_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
