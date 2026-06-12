#ifndef SCALAPACK_PAXPY_FN
#error SCALAPACK_PAXPY_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_LABEL
#error SCALAPACK_PVECTOR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_TYPE
#error SCALAPACK_PVECTOR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSCALAR_TYPE
#error SCALAPACK_PSCALAR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_ASSERT_EQ
#error SCALAPACK_PVECTOR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_source_and_dest_stride_updates_only_logical_elements(void) {
    TEST_SUITE(SCALAPACK_PVECTOR_LABEL " basic");
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": non-unit stride updates only logical elements");

    {
        int n = 3;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(2.0, 0.0);
        int ix = 7;
        int jx = 9;
        int iy = 5;
        int jy = 3;
        int incx = 2;
        int incy = 2;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[5] = {
            SCALAPACK_PVALUE(1.0, 1.0),   SCALAPACK_PVALUE(-90.0, 0.0), SCALAPACK_PVALUE(-4.0, 2.0),
            SCALAPACK_PVALUE(-91.0, 0.0), SCALAPACK_PVALUE(12.0, -3.0),
        };
        SCALAPACK_PVECTOR_TYPE y[6] = {
            SCALAPACK_PVALUE(-7.0, 0.0), SCALAPACK_PVALUE(33.0, 0.0), SCALAPACK_PVALUE(8.0, -1.0),
            SCALAPACK_PVALUE(44.0, 0.0), SCALAPACK_PVALUE(6.0, 5.0),  SCALAPACK_PVALUE(55.0, 0.0),
        };

        SCALAPACK_PAXPY_FN(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVALUE(-5.0, 2.0), SCALAPACK_PVECTOR_LABEL " axpy y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[2], SCALAPACK_PVALUE(0.0, 3.0), SCALAPACK_PVECTOR_LABEL " axpy y2");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[4], SCALAPACK_PVALUE(30.0, -1.0), SCALAPACK_PVECTOR_LABEL " axpy y4");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVALUE(33.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap y1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[3], SCALAPACK_PVALUE(44.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap y3");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[5], SCALAPACK_PVALUE(55.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap y5");
    }
}

static void test_distinct_source_and_dest_strides_map_elements_correctly(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": distinct source and dest strides map elements correctly");

    {
        int n = 2;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 2;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[3] = {
            SCALAPACK_PVALUE(2.0, -1.0),
            SCALAPACK_PVALUE(77.0, 0.0),
            SCALAPACK_PVALUE(5.0, 4.0),
        };
        SCALAPACK_PVECTOR_TYPE y[3] = {
            SCALAPACK_PVALUE(10.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 1.0),
            SCALAPACK_PVALUE(99.0, 0.0),
        };

        SCALAPACK_PAXPY_FN(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVALUE(12.0, -1.0), SCALAPACK_PVECTOR_LABEL " stride y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVALUE(4.0, 5.0), SCALAPACK_PVECTOR_LABEL " stride y1");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[2], SCALAPACK_PVALUE(99.0, 0.0), SCALAPACK_PVECTOR_LABEL " tail untouched");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        int ix = 42;
        int jx = 24;
        int iy = 19;
        int jy = 17;
        int incx = 1;
        int incy = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descy[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PVECTOR_TYPE x[2] = {
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 3.0),
        };
        SCALAPACK_PVECTOR_TYPE y[2] = {
            SCALAPACK_PVALUE(1.0, -1.0),
            SCALAPACK_PVALUE(7.0, 0.0),
        };

        SCALAPACK_PAXPY_FN(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], SCALAPACK_PVALUE(10.0, -1.0), SCALAPACK_PVECTOR_LABEL " offset y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], SCALAPACK_PVALUE(5.0, 3.0), SCALAPACK_PVECTOR_LABEL " offset y1");
    }
}

static void test_zero_length_quick_return_leaves_destination_unchanged(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": n = 0 quick return leaves destination unchanged");

    {
        int n = 0;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(5.0, -2.0);
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[1] = {SCALAPACK_PVALUE(7.0, -2.0)};
        SCALAPACK_PVECTOR_TYPE y[2] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
        };
        SCALAPACK_PVECTOR_TYPE expected0 = y[0];
        SCALAPACK_PVECTOR_TYPE expected1 = y[1];

        SCALAPACK_PAXPY_FN(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);

        SCALAPACK_PVECTOR_ASSERT_EQ(y[0], expected0, SCALAPACK_PVECTOR_LABEL " quick return y0");
        SCALAPACK_PVECTOR_ASSERT_EQ(y[1], expected1, SCALAPACK_PVECTOR_LABEL " quick return y1");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_source_and_dest_stride_updates_only_logical_elements();
    test_distinct_source_and_dest_strides_map_elements_correctly();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_leaves_destination_unchanged();
    print_test_summary(SCALAPACK_PVECTOR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
