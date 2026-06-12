#ifndef SCALAPACK_PDOT_FN
#error SCALAPACK_PDOT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_LABEL
#error SCALAPACK_PDOT_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_TYPE
#error SCALAPACK_PDOT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_VALUE
#error SCALAPACK_PDOT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_ASSERT_EQ
#error SCALAPACK_PDOT_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_STRIDED
#error SCALAPACK_PDOT_EXPECT_STRIDED must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DISTINCT
#error SCALAPACK_PDOT_EXPECT_DISTINCT must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_OFFSET
#error SCALAPACK_PDOT_EXPECT_OFFSET must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_uses_only_logical_elements(void) {
    TEST_SUITE(SCALAPACK_PDOT_LABEL " basic");
    TEST_CASE(SCALAPACK_PDOT_LABEL ": non-unit stride uses only logical elements");

    {
        int n = 3;
        int ix = 7;
        int jx = 9;
        int iy = 5;
        int jy = 3;
        int incx = 2;
        int incy = 2;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dot = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[5] = {
            SCALAPACK_PDOT_VALUE(1.0, 1.0),   SCALAPACK_PDOT_VALUE(-90.0, 0.0), SCALAPACK_PDOT_VALUE(-4.0, 2.0),
            SCALAPACK_PDOT_VALUE(-91.0, 0.0), SCALAPACK_PDOT_VALUE(12.0, -3.0),
        };
        SCALAPACK_PDOT_TYPE y[6] = {
            SCALAPACK_PDOT_VALUE(-7.0, 0.0), SCALAPACK_PDOT_VALUE(33.0, 0.0), SCALAPACK_PDOT_VALUE(8.0, -1.0),
            SCALAPACK_PDOT_VALUE(44.0, 0.0), SCALAPACK_PDOT_VALUE(6.0, 5.0),  SCALAPACK_PDOT_VALUE(55.0, 0.0),
        };

        SCALAPACK_PDOT_FN(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PDOT_ASSERT_EQ(dot, SCALAPACK_PDOT_EXPECT_STRIDED, SCALAPACK_PDOT_LABEL " dot stride");
    }
}

static void test_distinct_source_strides_map_elements_correctly(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": distinct source strides map elements correctly");

    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 2;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dot = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[3] = {
            SCALAPACK_PDOT_VALUE(2.0, -1.0),
            SCALAPACK_PDOT_VALUE(77.0, 0.0),
            SCALAPACK_PDOT_VALUE(5.0, 4.0),
        };
        SCALAPACK_PDOT_TYPE y[3] = {
            SCALAPACK_PDOT_VALUE(10.0, 0.0),
            SCALAPACK_PDOT_VALUE(-1.0, 1.0),
            SCALAPACK_PDOT_VALUE(99.0, 0.0),
        };

        SCALAPACK_PDOT_FN(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PDOT_ASSERT_EQ(dot, SCALAPACK_PDOT_EXPECT_DISTINCT, SCALAPACK_PDOT_LABEL " dot distinct stride");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        int ix = 42;
        int jx = 24;
        int iy = 19;
        int jy = 17;
        int incx = 1;
        int incy = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descy[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PDOT_TYPE dot = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[2] = {
            SCALAPACK_PDOT_VALUE(9.0, 0.0),
            SCALAPACK_PDOT_VALUE(-2.0, 3.0),
        };
        SCALAPACK_PDOT_TYPE y[2] = {
            SCALAPACK_PDOT_VALUE(1.0, -1.0),
            SCALAPACK_PDOT_VALUE(7.0, 0.0),
        };

        SCALAPACK_PDOT_FN(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PDOT_ASSERT_EQ(dot, SCALAPACK_PDOT_EXPECT_OFFSET, SCALAPACK_PDOT_LABEL " dot offset");
    }
}

static void test_zero_length_quick_return_sets_zero(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": n = 0 quick return sets zero");

    {
        int n = 0;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dot = SCALAPACK_PDOT_VALUE(77.0, 1.0);
        SCALAPACK_PDOT_TYPE x[1] = {SCALAPACK_PDOT_VALUE(7.0, -2.0)};
        SCALAPACK_PDOT_TYPE y[1] = {SCALAPACK_PDOT_VALUE(-2.0, 3.0)};

        SCALAPACK_PDOT_FN(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PDOT_ASSERT_EQ(dot, SCALAPACK_PDOT_VALUE(0.0, 0.0), SCALAPACK_PDOT_LABEL " dot quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_uses_only_logical_elements();
    test_distinct_source_strides_map_elements_correctly();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_sets_zero();
    print_test_summary(SCALAPACK_PDOT_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
