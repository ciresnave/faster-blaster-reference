/* Test for dasum_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dasum_batch_(int *n, double *x, int *incx, int *batch_size, double *sums);

static void test_dasum_batch_basic(void) {
    TEST_SUITE("dasum_batch_ basic");

    TEST_CASE("computes two contiguous batch absolute sums");
    {
        int n = 3;
        int incx = 1;
        int batch_size = 2;
        double x[6] = {1.0, -2.0, 3.0, -4.0, 5.0, -6.0};
        double sums[2] = {0.0, 0.0};

        dasum_batch_(&n, x, &incx, &batch_size, sums);
        ASSERT_EQ_DBL(sums[0], 6.0, 1e-12, "batch0 asum");
        ASSERT_EQ_DBL(sums[1], 15.0, 1e-12, "batch1 asum");
    }

    TEST_CASE("supports non-unit increments per batch vector");
    {
        int n = 2;
        int incx = 2;
        int batch_size = 2;
        double x[8] = {1.0, 99.0, -2.0, 98.0, -3.0, 97.0, 4.0, 96.0};
        double sums[2] = {0.0, 0.0};

        dasum_batch_(&n, x, &incx, &batch_size, sums);
        ASSERT_EQ_DBL(sums[0], 3.0, 1e-12, "strided batch0 asum");
        ASSERT_EQ_DBL(sums[1], 7.0, 1e-12, "strided batch1 asum");
    }

    TEST_CASE("zero batch leaves outputs unchanged");
    {
        int n = 2;
        int incx = 1;
        int batch_size = 0;
        double x[2] = {1.0, -2.0};
        double sums[2] = {11.0, -7.0};

        dasum_batch_(&n, x, &incx, &batch_size, sums);
        ASSERT_EQ_DBL(sums[0], 11.0, 1e-12, "zero batch sum[0]");
        ASSERT_EQ_DBL(sums[1], -7.0, 1e-12, "zero batch sum[1]");
    }
}

int main(void) {
    srand(42);
    test_dasum_batch_basic();
    print_test_summary("dasum_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
