/* Test for dnorm_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dnorm_batch_(int *n, double *x, int *incx, int *batch_size, double *norms);

static void test_dnorm_batch_basic(void) {
    TEST_SUITE("dnorm_batch_ basic");

    TEST_CASE("computes two contiguous batch infinity norms");
    {
        int n = 3;
        int incx = 1;
        int batch_size = 2;
        double x[6] = {1.0, -5.0, 3.0, -4.0, 2.0, -6.0};
        double norms[2] = {0.0, 0.0};

        dnorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 5.0, 1e-12, "batch0 norm");
        ASSERT_EQ_DBL(norms[1], 6.0, 1e-12, "batch1 norm");
    }

    TEST_CASE("supports non-unit increments per batch vector");
    {
        int n = 2;
        int incx = 2;
        int batch_size = 2;
        double x[8] = {1.0, 99.0, -5.0, 98.0, -4.0, 97.0, 2.0, 96.0};
        double norms[2] = {0.0, 0.0};

        dnorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 5.0, 1e-12, "strided batch0 norm");
        ASSERT_EQ_DBL(norms[1], 4.0, 1e-12, "strided batch1 norm");
    }

    TEST_CASE("zero batch leaves outputs unchanged");
    {
        int n = 2;
        int incx = 1;
        int batch_size = 0;
        double x[2] = {1.0, -5.0};
        double norms[2] = {11.0, -7.0};

        dnorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 11.0, 1e-12, "zero batch norm[0]");
        ASSERT_EQ_DBL(norms[1], -7.0, 1e-12, "zero batch norm[1]");
    }
}

int main(void) {
    srand(42);
    test_dnorm_batch_basic();
    print_test_summary("dnorm_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
