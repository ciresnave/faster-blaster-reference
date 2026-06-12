#ifndef SCALAPACK_PGEMV_FN
#error SCALAPACK_PGEMV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMV_LABEL
#error SCALAPACK_PGEMV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMV_TYPE
#error SCALAPACK_PGEMV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMV_ASSERT_EQ
#error SCALAPACK_PGEMV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_strides_apply_only_to_logical_elements(void) {
    TEST_SUITE(SCALAPACK_PGEMV_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEMV_LABEL ": non-unit strides update only logical elements");

    {
        char trans = 'N';
        int m = 3;
        int n = 2;
        SCALAPACK_PGEMV_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMV_TYPE beta = SCALAPACK_PVALUE(1.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ix = 7;
        int jx = 9;
        int iy = 5;
        int jy = 3;
        int incx = 2;
        int incy = 2;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PGEMV_TYPE a[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(6.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE x[3] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-90.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE y[6] = {
            SCALAPACK_PVALUE(10.0, 0.0),
            SCALAPACK_PVALUE(33.0, 0.0),
            SCALAPACK_PVALUE(20.0, 0.0),
            SCALAPACK_PVALUE(44.0, 0.0),
            SCALAPACK_PVALUE(30.0, 0.0),
            SCALAPACK_PVALUE(55.0, 0.0),
        };

        SCALAPACK_PGEMV_FN(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy,
                           &jy, descy, &incy);

        SCALAPACK_PGEMV_ASSERT_EQ(y[0], SCALAPACK_PVALUE(24.0, 0.0), SCALAPACK_PGEMV_LABEL " y0");
        SCALAPACK_PGEMV_ASSERT_EQ(y[2], SCALAPACK_PVALUE(39.0, 0.0), SCALAPACK_PGEMV_LABEL " y2");
        SCALAPACK_PGEMV_ASSERT_EQ(y[4], SCALAPACK_PVALUE(54.0, 0.0), SCALAPACK_PGEMV_LABEL " y4");
        SCALAPACK_PGEMV_ASSERT_EQ(y[1], SCALAPACK_PVALUE(33.0, 0.0), SCALAPACK_PGEMV_LABEL " gap y1");
        SCALAPACK_PGEMV_ASSERT_EQ(y[3], SCALAPACK_PVALUE(44.0, 0.0), SCALAPACK_PGEMV_LABEL " gap y3");
        SCALAPACK_PGEMV_ASSERT_EQ(y[5], SCALAPACK_PVALUE(55.0, 0.0), SCALAPACK_PGEMV_LABEL " gap y5");
    }
}

static void test_transpose_path_and_distinct_strides_map_correctly(void) {
    TEST_CASE(SCALAPACK_PGEMV_LABEL ": transpose path and distinct strides map correctly");

    {
        char trans = 'T';
        int m = 2;
        int n = 3;
        SCALAPACK_PGEMV_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMV_TYPE beta = SCALAPACK_PVALUE(0.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 2;
        int incy = 2;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PGEMV_TYPE a[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(6.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE x[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(88.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE y[5] = {
            SCALAPACK_PVALUE(-7.0, 0.0),
            SCALAPACK_PVALUE(71.0, 0.0),
            SCALAPACK_PVALUE(-8.0, 0.0),
            SCALAPACK_PVALUE(72.0, 0.0),
            SCALAPACK_PVALUE(-9.0, 0.0),
        };

        SCALAPACK_PGEMV_FN(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy,
                           &jy, descy, &incy);

        SCALAPACK_PGEMV_ASSERT_EQ(y[0], SCALAPACK_PVALUE(5.0, 0.0), SCALAPACK_PGEMV_LABEL " transpose y0");
        SCALAPACK_PGEMV_ASSERT_EQ(y[2], SCALAPACK_PVALUE(11.0, 0.0), SCALAPACK_PGEMV_LABEL " transpose y2");
        SCALAPACK_PGEMV_ASSERT_EQ(y[4], SCALAPACK_PVALUE(17.0, 0.0), SCALAPACK_PGEMV_LABEL " transpose y4");
        SCALAPACK_PGEMV_ASSERT_EQ(y[1], SCALAPACK_PVALUE(71.0, 0.0), SCALAPACK_PGEMV_LABEL " gap y1");
        SCALAPACK_PGEMV_ASSERT_EQ(y[3], SCALAPACK_PVALUE(72.0, 0.0), SCALAPACK_PGEMV_LABEL " gap y3");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PGEMV_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        SCALAPACK_PGEMV_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMV_TYPE beta = SCALAPACK_PVALUE(1.0, 0.0);
        int ia = 42;
        int ja = 24;
        int ix = 17;
        int jx = 19;
        int iy = 29;
        int jy = 31;
        int incx = 1;
        int incy = 1;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descx[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int descy[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        SCALAPACK_PGEMV_TYPE a[4] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(7.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE x[2] = {
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
        };
        SCALAPACK_PGEMV_TYPE y[2] = {
            SCALAPACK_PVALUE(10.0, 0.0),
            SCALAPACK_PVALUE(20.0, 0.0),
        };

        SCALAPACK_PGEMV_FN(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy,
                           &jy, descy, &incy);

        SCALAPACK_PGEMV_ASSERT_EQ(y[0], SCALAPACK_PVALUE(13.0, 0.0), SCALAPACK_PGEMV_LABEL " offset y0");
        SCALAPACK_PGEMV_ASSERT_EQ(y[1], SCALAPACK_PVALUE(25.0, 0.0), SCALAPACK_PGEMV_LABEL " offset y1");
    }
}

static void test_zero_columns_quick_return_leaves_destination_unchanged(void) {
    TEST_CASE(SCALAPACK_PGEMV_LABEL ": zero columns quick return leaves destination unchanged");

    {
        char trans = 'N';
        int m = 2;
        int n = 0;
        SCALAPACK_PGEMV_TYPE alpha = SCALAPACK_PVALUE(5.0, -2.0);
        SCALAPACK_PGEMV_TYPE beta = SCALAPACK_PVALUE(3.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PGEMV_TYPE a[1] = {SCALAPACK_PVALUE(7.0, 0.0)};
        SCALAPACK_PGEMV_TYPE x[1] = {SCALAPACK_PVALUE(-2.0, 0.0)};
        SCALAPACK_PGEMV_TYPE y[2] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
        };
        SCALAPACK_PGEMV_TYPE expected0 = y[0];
        SCALAPACK_PGEMV_TYPE expected1 = y[1];

        SCALAPACK_PGEMV_FN(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy,
                           &jy, descy, &incy);

        SCALAPACK_PGEMV_ASSERT_EQ(y[0], expected0, SCALAPACK_PGEMV_LABEL " quick return y0");
        SCALAPACK_PGEMV_ASSERT_EQ(y[1], expected1, SCALAPACK_PGEMV_LABEL " quick return y1");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_strides_apply_only_to_logical_elements();
    test_transpose_path_and_distinct_strides_map_correctly();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_columns_quick_return_leaves_destination_unchanged();
    print_test_summary(SCALAPACK_PGEMV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
