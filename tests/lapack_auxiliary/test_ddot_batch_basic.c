/* Test for ddot_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ddot_batch_(int *n, double *x, int *incx, int *stride_x, double *y, int *incy, int *stride_y, double *dot, int *batch_size, int *info);

static void test_ddot_batch_basic(void) {
    TEST_SUITE("ddot_batch_ basic");

    TEST_CASE("computes two batch dot products with explicit strides");
    {
        int n = 3;
        int incx = 1;
        int stride_x = 3;
        int incy = 1;
        int stride_y = 3;
        int batch_size = 2;
        int info = -1;
        double x[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double y[6] = {7.0, 8.0, 9.0, 1.0, 2.0, 3.0};
        double dot[2] = {0.0, 0.0};

        ddot_batch_(&n, x, &incx, &stride_x, y, &incy, &stride_y, dot, &batch_size, &info);
        ASSERT_EQ_INT(info, 0, "info success");
        ASSERT_EQ_DBL(dot[0], 50.0, 1e-12, "batch0 dot");
        ASSERT_EQ_DBL(dot[1], 32.0, 1e-12, "batch1 dot");
    }

    TEST_CASE("supports padded batch strides");
    {
        int n = 2;
        int incx = 1;
        int stride_x = 3;
        int incy = 1;
        int stride_y = 3;
        int batch_size = 2;
        int info = -1;
        double x[6] = {1.0, 2.0, 99.0, 3.0, 4.0, 98.0};
        double y[6] = {5.0, 6.0, 97.0, 7.0, 8.0, 96.0};
        double dot[2] = {0.0, 0.0};

        ddot_batch_(&n, x, &incx, &stride_x, y, &incy, &stride_y, dot, &batch_size, &info);
        ASSERT_EQ_INT(info, 0, "padded stride info success");
        ASSERT_EQ_DBL(dot[0], 17.0, 1e-12, "padded batch0 dot");
        ASSERT_EQ_DBL(dot[1], 53.0, 1e-12, "padded batch1 dot");
    }

    TEST_CASE("negative n reports parameter error");
    {
        int n = -1;
        int incx = 1;
        int stride_x = 1;
        int incy = 1;
        int stride_y = 1;
        int batch_size = 1;
        int info = 123;
        double x[1] = {1.0};
        double y[1] = {2.0};
        double dot[1] = {9.0};

        ddot_batch_(&n, x, &incx, &stride_x, y, &incy, &stride_y, dot, &batch_size, &info);
        ASSERT_EQ_INT(info, -1, "negative n info");
        ASSERT_EQ_DBL(dot[0], 9.0, 1e-12, "negative n leaves output unchanged");
    }
}

int main(void) {
    srand(42);
    test_ddot_batch_basic();
    print_test_summary("ddot_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
