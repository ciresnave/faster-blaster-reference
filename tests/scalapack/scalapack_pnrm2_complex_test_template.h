#ifndef SCALAPACK_PNRM2_FN
#error SCALAPACK_PNRM2_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PNRM2_LABEL
#error SCALAPACK_PNRM2_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PNRM2_VALUE_TYPE
#error SCALAPACK_PNRM2_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PNRM2_RESULT_TYPE
#error SCALAPACK_PNRM2_RESULT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PNRM2_MAKE_VALUE
#error SCALAPACK_PNRM2_MAKE_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PNRM2_ASSERT_EQ
#error SCALAPACK_PNRM2_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_accumulates_the_complex_euclidean_norm(void) {
    TEST_SUITE(SCALAPACK_PNRM2_LABEL " basic");
    TEST_CASE(SCALAPACK_PNRM2_LABEL ": non-unit stride accumulates the complex Euclidean norm");

    {
        int n = 3;
        int ix = 7;
        int jx = 9;
        int incx = 2;
        int descx[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        SCALAPACK_PNRM2_RESULT_TYPE norm = (SCALAPACK_PNRM2_RESULT_TYPE)-1.0;
        SCALAPACK_PNRM2_VALUE_TYPE x[5] = {
            SCALAPACK_PNRM2_MAKE_VALUE(3.0, 4.0),
            SCALAPACK_PNRM2_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PNRM2_MAKE_VALUE(0.0, 0.0),
            SCALAPACK_PNRM2_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PNRM2_MAKE_VALUE(0.0, 0.0),
        };

        SCALAPACK_PNRM2_FN(&n, &norm, x, &ix, &jx, descx, &incx);
        SCALAPACK_PNRM2_ASSERT_EQ(norm, (SCALAPACK_PNRM2_RESULT_TYPE)5.0, SCALAPACK_PNRM2_LABEL " non-unit stride norm");
    }
}

static void test_real_and_imaginary_parts_combine_in_quadrature(void) {
    TEST_CASE(SCALAPACK_PNRM2_LABEL ": real and imaginary parts combine in quadrature");

    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        SCALAPACK_PNRM2_RESULT_TYPE norm = (SCALAPACK_PNRM2_RESULT_TYPE)-1.0;
        SCALAPACK_PNRM2_VALUE_TYPE x[2] = {
            SCALAPACK_PNRM2_MAKE_VALUE(0.0, 4.0),
            SCALAPACK_PNRM2_MAKE_VALUE(3.0, 0.0),
        };

        SCALAPACK_PNRM2_FN(&n, &norm, x, &ix, &jx, descx, &incx);
        SCALAPACK_PNRM2_ASSERT_EQ(norm, (SCALAPACK_PNRM2_RESULT_TYPE)5.0, SCALAPACK_PNRM2_LABEL " quadrature norm");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PNRM2_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        int ix = 42;
        int jx = 24;
        int incx = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        SCALAPACK_PNRM2_RESULT_TYPE norm = (SCALAPACK_PNRM2_RESULT_TYPE)-1.0;
        SCALAPACK_PNRM2_VALUE_TYPE x[2] = {
            SCALAPACK_PNRM2_MAKE_VALUE(3.0, 0.0),
            SCALAPACK_PNRM2_MAKE_VALUE(4.0, 0.0),
        };

        SCALAPACK_PNRM2_FN(&n, &norm, x, &ix, &jx, descx, &incx);
        SCALAPACK_PNRM2_ASSERT_EQ(norm, (SCALAPACK_PNRM2_RESULT_TYPE)5.0, SCALAPACK_PNRM2_LABEL " offset norm");
    }
}

static void test_zero_length_quick_return_returns_zero(void) {
    TEST_CASE(SCALAPACK_PNRM2_LABEL ": n = 0 quick return returns zero");

    {
        int n = 0;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        SCALAPACK_PNRM2_RESULT_TYPE norm = (SCALAPACK_PNRM2_RESULT_TYPE)-1.0;
        SCALAPACK_PNRM2_VALUE_TYPE x[1] = {SCALAPACK_PNRM2_MAKE_VALUE(7.0, -2.0)};

        SCALAPACK_PNRM2_FN(&n, &norm, x, &ix, &jx, descx, &incx);
        SCALAPACK_PNRM2_ASSERT_EQ(norm, (SCALAPACK_PNRM2_RESULT_TYPE)0.0, SCALAPACK_PNRM2_LABEL " quick return norm");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_accumulates_the_complex_euclidean_norm();
    test_real_and_imaginary_parts_combine_in_quadrature();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_returns_zero();
    print_test_summary(SCALAPACK_PNRM2_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}