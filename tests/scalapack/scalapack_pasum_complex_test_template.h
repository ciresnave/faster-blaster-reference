#ifndef SCALAPACK_PASUM_FN
#error SCALAPACK_PASUM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PASUM_LABEL
#error SCALAPACK_PASUM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PASUM_VALUE_TYPE
#error SCALAPACK_PASUM_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PASUM_RESULT_TYPE
#error SCALAPACK_PASUM_RESULT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PASUM_MAKE_VALUE
#error SCALAPACK_PASUM_MAKE_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PASUM_ASSERT_EQ
#error SCALAPACK_PASUM_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_sums_absolute_real_and_imaginary_parts(void) {
    TEST_SUITE(SCALAPACK_PASUM_LABEL " basic");
    TEST_CASE(SCALAPACK_PASUM_LABEL ": non-unit stride sums absolute real and imaginary parts");

    {
        int n = 3;
        int ix = 7;
        int jx = 9;
        int incx = 2;
        int descx[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        SCALAPACK_PASUM_RESULT_TYPE asum = (SCALAPACK_PASUM_RESULT_TYPE)-1.0;
        SCALAPACK_PASUM_VALUE_TYPE x[5] = {
            SCALAPACK_PASUM_MAKE_VALUE(1.0, 2.0),
            SCALAPACK_PASUM_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PASUM_MAKE_VALUE(-3.0, 4.0),
            SCALAPACK_PASUM_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PASUM_MAKE_VALUE(0.0, 0.0),
        };

        SCALAPACK_PASUM_FN(&n, &asum, x, &ix, &jx, descx, &incx);
        SCALAPACK_PASUM_ASSERT_EQ(asum, (SCALAPACK_PASUM_RESULT_TYPE)10.0, SCALAPACK_PASUM_LABEL " non-unit stride sum");
    }
}

static void test_mixed_sign_components_contribute_positively(void) {
    TEST_CASE(SCALAPACK_PASUM_LABEL ": mixed-sign components contribute positively to the sum");

    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        SCALAPACK_PASUM_RESULT_TYPE asum = (SCALAPACK_PASUM_RESULT_TYPE)-1.0;
        SCALAPACK_PASUM_VALUE_TYPE x[2] = {
            SCALAPACK_PASUM_MAKE_VALUE(-2.0, 0.0),
            SCALAPACK_PASUM_MAKE_VALUE(0.0, -3.0),
        };

        SCALAPACK_PASUM_FN(&n, &asum, x, &ix, &jx, descx, &incx);
        SCALAPACK_PASUM_ASSERT_EQ(asum, (SCALAPACK_PASUM_RESULT_TYPE)5.0, SCALAPACK_PASUM_LABEL " absolute component sum");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PASUM_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        int ix = 42;
        int jx = 24;
        int incx = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        SCALAPACK_PASUM_RESULT_TYPE asum = (SCALAPACK_PASUM_RESULT_TYPE)-1.0;
        SCALAPACK_PASUM_VALUE_TYPE x[2] = {
            SCALAPACK_PASUM_MAKE_VALUE(2.0, 0.0),
            SCALAPACK_PASUM_MAKE_VALUE(1.0, 1.0),
        };

        SCALAPACK_PASUM_FN(&n, &asum, x, &ix, &jx, descx, &incx);
        SCALAPACK_PASUM_ASSERT_EQ(asum, (SCALAPACK_PASUM_RESULT_TYPE)4.0, SCALAPACK_PASUM_LABEL " offset sum");
    }
}

static void test_zero_length_quick_return_returns_zero(void) {
    TEST_CASE(SCALAPACK_PASUM_LABEL ": n = 0 quick return returns zero");

    {
        int n = 0;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        SCALAPACK_PASUM_RESULT_TYPE asum = (SCALAPACK_PASUM_RESULT_TYPE)-1.0;
        SCALAPACK_PASUM_VALUE_TYPE x[1] = {SCALAPACK_PASUM_MAKE_VALUE(7.0, -2.0)};

        SCALAPACK_PASUM_FN(&n, &asum, x, &ix, &jx, descx, &incx);
        SCALAPACK_PASUM_ASSERT_EQ(asum, (SCALAPACK_PASUM_RESULT_TYPE)0.0, SCALAPACK_PASUM_LABEL " quick return sum");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_sums_absolute_real_and_imaginary_parts();
    test_mixed_sign_components_contribute_positively();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_returns_zero();
    print_test_summary(SCALAPACK_PASUM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}