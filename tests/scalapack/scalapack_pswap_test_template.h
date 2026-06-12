#ifndef SCALAPACK_PSWAP_FN
#error SCALAPACK_PSWAP_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_LABEL
#error SCALAPACK_PVECTOR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_TYPE
#error SCALAPACK_PVECTOR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_MAKE
#error SCALAPACK_PVECTOR_MAKE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_ASSERT_EQ
#error SCALAPACK_PVECTOR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_swaps_only_logical_elements(void) {
    TEST_SUITE(SCALAPACK_PVECTOR_LABEL " basic");
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": non-unit stride swaps only logical elements");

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
        SCALAPACK_PVECTOR_TYPE x[5] = {
            SCALAPACK_PVECTOR_MAKE(1.0, 1.0),   SCALAPACK_PVECTOR_MAKE(-90.0, 0.0), SCALAPACK_PVECTOR_MAKE(-4.0, 2.0),
            SCALAPACK_PVECTOR_MAKE(-91.0, 0.0), SCALAPACK_PVECTOR_MAKE(12.0, -3.0),
        };
        SCALAPACK_PVECTOR_TYPE y[6] = {
            SCALAPACK_PVECTOR_MAKE(-7.0, 0.0), SCALAPACK_PVECTOR_MAKE(33.0, 0.0), SCALAPACK_PVECTOR_MAKE(8.0, -1.0),
            SCALAPACK_PVECTOR_MAKE(44.0, 0.0), SCALAPACK_PVECTOR_MAKE(6.0, 5.0),  SCALAPACK_PVECTOR_MAKE(55.0, 0.0),
        };

        SCALAPACK_PSWAP_FN(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVECTOR_MAKE(-7.0, 0.0), SCALAPACK_PVECTOR_LABEL " swap x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[2], SCALAPACK_PVECTOR_MAKE(8.0, -1.0), SCALAPACK_PVECTOR_LABEL " swap x2");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[4], SCALAPACK_PVECTOR_MAKE(6.0, 5.0), SCALAPACK_PVECTOR_LABEL " swap x4");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVECTOR_MAKE(1.0, 1.0), SCALAPACK_PVECTOR_LABEL " swap y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[2], SCALAPACK_PVECTOR_MAKE(-4.0, 2.0), SCALAPACK_PVECTOR_LABEL " swap y2");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[4], SCALAPACK_PVECTOR_MAKE(12.0, -3.0), SCALAPACK_PVECTOR_LABEL " swap y4");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVECTOR_MAKE(-90.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVECTOR_MAKE(33.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap y1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[5], SCALAPACK_PVECTOR_MAKE(55.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap y5");
    }
}

static void test_distinct_source_and_dest_strides_swap_correct_positions(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": distinct source and dest strides swap correct positions");

    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 2;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[3] = {
            SCALAPACK_PVECTOR_MAKE(2.0, -1.0),
            SCALAPACK_PVECTOR_MAKE(5.0, 4.0),
            SCALAPACK_PVECTOR_MAKE(99.0, 0.0),
        };
        SCALAPACK_PVECTOR_TYPE y[4] = {
            SCALAPACK_PVECTOR_MAKE(7.0, 0.0),
            SCALAPACK_PVECTOR_MAKE(77.0, 0.0),
            SCALAPACK_PVECTOR_MAKE(-3.0, 1.0),
            SCALAPACK_PVECTOR_MAKE(88.0, 0.0),
        };

        SCALAPACK_PSWAP_FN(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVECTOR_MAKE(7.0, 0.0), SCALAPACK_PVECTOR_LABEL " stride x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVECTOR_MAKE(-3.0, 1.0), SCALAPACK_PVECTOR_LABEL " stride x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[2], SCALAPACK_PVECTOR_MAKE(99.0, 0.0),
                                    SCALAPACK_PVECTOR_LABEL " stride x2 untouched");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVECTOR_MAKE(2.0, -1.0), SCALAPACK_PVECTOR_LABEL " stride y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[2], SCALAPACK_PVECTOR_MAKE(5.0, 4.0), SCALAPACK_PVECTOR_LABEL " stride y2");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVECTOR_MAKE(77.0, 0.0),
                                    SCALAPACK_PVECTOR_LABEL " stride y1 untouched");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[3], SCALAPACK_PVECTOR_MAKE(88.0, 0.0),
                                    SCALAPACK_PVECTOR_LABEL " stride y3 untouched");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": offset arguments are ignored and do not shift the base pointer");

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
        SCALAPACK_PVECTOR_TYPE x[2] = {
            SCALAPACK_PVECTOR_MAKE(9.0, 0.0),
            SCALAPACK_PVECTOR_MAKE(-2.0, 3.0),
        };
        SCALAPACK_PVECTOR_TYPE y[2] = {
            SCALAPACK_PVECTOR_MAKE(1.0, -1.0),
            SCALAPACK_PVECTOR_MAKE(7.0, 0.0),
        };

        SCALAPACK_PSWAP_FN(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVECTOR_MAKE(1.0, -1.0), SCALAPACK_PVECTOR_LABEL " offset x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVECTOR_MAKE(7.0, 0.0), SCALAPACK_PVECTOR_LABEL " offset x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVECTOR_MAKE(9.0, 0.0), SCALAPACK_PVECTOR_LABEL " offset y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVECTOR_MAKE(-2.0, 3.0), SCALAPACK_PVECTOR_LABEL " offset y1");
    }
}

static void test_zero_length_quick_return_leaves_both_vectors_unchanged(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": n = 0 quick return leaves both vectors unchanged");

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
        SCALAPACK_PVECTOR_TYPE x[2] = {
            SCALAPACK_PVECTOR_MAKE(5.0, 1.0),
            SCALAPACK_PVECTOR_MAKE(-3.0, 2.0),
        };
        SCALAPACK_PVECTOR_TYPE y[2] = {
            SCALAPACK_PVECTOR_MAKE(7.0, -2.0),
            SCALAPACK_PVECTOR_MAKE(4.0, 0.0),
        };
        SCALAPACK_PVECTOR_TYPE expected_x0 = x[0];
        SCALAPACK_PVECTOR_TYPE expected_x1 = x[1];
        SCALAPACK_PVECTOR_TYPE expected_y0 = y[0];
        SCALAPACK_PVECTOR_TYPE expected_y1 = y[1];

        SCALAPACK_PSWAP_FN(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], expected_x0, SCALAPACK_PVECTOR_LABEL " quick return x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], expected_x1, SCALAPACK_PVECTOR_LABEL " quick return x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], expected_y0, SCALAPACK_PVECTOR_LABEL " quick return y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], expected_y1, SCALAPACK_PVECTOR_LABEL " quick return y1");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_swaps_only_logical_elements();
    test_distinct_source_and_dest_strides_swap_correct_positions();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_leaves_both_vectors_unchanged();
    print_test_summary(SCALAPACK_PVECTOR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
