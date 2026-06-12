/* Test for sdot_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sdot_batch_(int *n, float *x, int *incx, float *y, int *incy, int *batch_size, float *dots);

static void test_sdot_batch_basic(void) {
    TEST_SUITE("sdot_batch_ basic");

    TEST_CASE("computes two contiguous batch dot products");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int batch_size = 2;
        float x[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float y[6] = {7.0f, 8.0f, 9.0f, 1.0f, 2.0f, 3.0f};
        float dots[2] = {0.0f, 0.0f};

        sdot_batch_(&n, x, &incx, y, &incy, &batch_size, dots);
        ASSERT_EQ_FLT(dots[0], 50.0f, 1e-6f, "batch0 dot");
        ASSERT_EQ_FLT(dots[1], 32.0f, 1e-6f, "batch1 dot");
    }

    TEST_CASE("supports non-unit increments per batch vector");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int batch_size = 2;
        float x[8] = {1.0f, 99.0f, 2.0f, 98.0f, 3.0f, 97.0f, 4.0f, 96.0f};
        float y[8] = {5.0f, 95.0f, 6.0f, 94.0f, 7.0f, 93.0f, 8.0f, 92.0f};
        float dots[2] = {0.0f, 0.0f};

        sdot_batch_(&n, x, &incx, y, &incy, &batch_size, dots);
        ASSERT_EQ_FLT(dots[0], 17.0f, 1e-6f, "strided batch0 dot");
        ASSERT_EQ_FLT(dots[1], 53.0f, 1e-6f, "strided batch1 dot");
    }

    TEST_CASE("zero batch leaves outputs unchanged");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int batch_size = 0;
        float x[3] = {1.0f, 2.0f, 3.0f};
        float y[3] = {4.0f, 5.0f, 6.0f};
        float dots[2] = {11.0f, -7.0f};

        sdot_batch_(&n, x, &incx, y, &incy, &batch_size, dots);
        ASSERT_EQ_FLT(dots[0], 11.0f, 1e-6f, "zero batch dot[0]");
        ASSERT_EQ_FLT(dots[1], -7.0f, 1e-6f, "zero batch dot[1]");
    }
}

int main(void) {
    srand(42);
    test_sdot_batch_basic();
    print_test_summary("sdot_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
