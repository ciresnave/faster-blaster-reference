#ifndef SCALAPACK_PAMAX_FN
#error SCALAPACK_PAMAX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PAMAX_LABEL
#error SCALAPACK_PAMAX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PAMAX_VALUE_TYPE
#error SCALAPACK_PAMAX_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PAMAX_RESULT_TYPE
#error SCALAPACK_PAMAX_RESULT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PAMAX_MAKE_VALUE
#error SCALAPACK_PAMAX_MAKE_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PAMAX_ASSERT_EQ
#error SCALAPACK_PAMAX_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_returns_expected_index_and_magnitude(void) {
    TEST_SUITE(SCALAPACK_PAMAX_LABEL " basic");
    TEST_CASE(SCALAPACK_PAMAX_LABEL ": non-unit stride returns 1-based index and magnitude");

    {
        int n = 3;
        int ix = 7;
        int jx = 9;
        int incx = 2;
        int descx[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int indx = -1;
        SCALAPACK_PAMAX_RESULT_TYPE amax = (SCALAPACK_PAMAX_RESULT_TYPE)-1.0;
        SCALAPACK_PAMAX_VALUE_TYPE x[5] = {
            SCALAPACK_PAMAX_MAKE_VALUE(1.0, 1.0),
            SCALAPACK_PAMAX_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PAMAX_MAKE_VALUE(3.0, 4.0),
            SCALAPACK_PAMAX_MAKE_VALUE(-99.0, 17.0),
            SCALAPACK_PAMAX_MAKE_VALUE(-2.0, 0.0),
        };

        SCALAPACK_PAMAX_FN(&n, &amax, &indx, x, &ix, &jx, descx, &incx);

        ASSERT_EQ_INT(indx, 2, SCALAPACK_PAMAX_LABEL " non-unit stride index");
        SCALAPACK_PAMAX_ASSERT_EQ(amax, (SCALAPACK_PAMAX_RESULT_TYPE)5.0, SCALAPACK_PAMAX_LABEL " non-unit stride magnitude");
    }
}

static void test_tie_returns_first_maximum_position(void) {
    TEST_CASE(SCALAPACK_PAMAX_LABEL ": ties return the first maximum position");

    {
        int n = 3;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        int indx = -1;
        SCALAPACK_PAMAX_RESULT_TYPE amax = (SCALAPACK_PAMAX_RESULT_TYPE)-1.0;
        SCALAPACK_PAMAX_VALUE_TYPE x[3] = {
            SCALAPACK_PAMAX_MAKE_VALUE(3.0, 4.0),
            SCALAPACK_PAMAX_MAKE_VALUE(4.0, 3.0),
            SCALAPACK_PAMAX_MAKE_VALUE(1.0, 0.0),
        };

        SCALAPACK_PAMAX_FN(&n, &amax, &indx, x, &ix, &jx, descx, &incx);

        ASSERT_EQ_INT(indx, 1, SCALAPACK_PAMAX_LABEL " first maximum index");
        SCALAPACK_PAMAX_ASSERT_EQ(amax, (SCALAPACK_PAMAX_RESULT_TYPE)5.0, SCALAPACK_PAMAX_LABEL " first maximum magnitude");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PAMAX_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        int ix = 42;
        int jx = 24;
        int incx = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int indx = -1;
        SCALAPACK_PAMAX_RESULT_TYPE amax = (SCALAPACK_PAMAX_RESULT_TYPE)-1.0;
        SCALAPACK_PAMAX_VALUE_TYPE x[2] = {
            SCALAPACK_PAMAX_MAKE_VALUE(2.0, 0.0),
            SCALAPACK_PAMAX_MAKE_VALUE(1.0, 1.0),
        };

        SCALAPACK_PAMAX_FN(&n, &amax, &indx, x, &ix, &jx, descx, &incx);

        ASSERT_EQ_INT(indx, 1, SCALAPACK_PAMAX_LABEL " offset index");
        SCALAPACK_PAMAX_ASSERT_EQ(amax, (SCALAPACK_PAMAX_RESULT_TYPE)2.0, SCALAPACK_PAMAX_LABEL " offset magnitude");
    }
}

static void test_zero_length_quick_return_clears_outputs(void) {
    TEST_CASE(SCALAPACK_PAMAX_LABEL ": n = 0 quick return clears outputs");

    {
        int n = 0;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        int indx = -1;
        SCALAPACK_PAMAX_RESULT_TYPE amax = (SCALAPACK_PAMAX_RESULT_TYPE)-1.0;
        SCALAPACK_PAMAX_VALUE_TYPE x[1] = {SCALAPACK_PAMAX_MAKE_VALUE(7.0, -2.0)};

        SCALAPACK_PAMAX_FN(&n, &amax, &indx, x, &ix, &jx, descx, &incx);

        ASSERT_EQ_INT(indx, 0, SCALAPACK_PAMAX_LABEL " quick return index");
        SCALAPACK_PAMAX_ASSERT_EQ(amax, (SCALAPACK_PAMAX_RESULT_TYPE)0.0, SCALAPACK_PAMAX_LABEL " quick return magnitude");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_returns_expected_index_and_magnitude();
    test_tie_returns_first_maximum_position();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_clears_outputs();
    print_test_summary(SCALAPACK_PAMAX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}