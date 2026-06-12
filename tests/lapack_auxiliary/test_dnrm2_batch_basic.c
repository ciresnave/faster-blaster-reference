/* Test for dnrm2_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dnrm2_batch_(int *n, double *x, int *incx, int *batch_size, double *norms);

static void test_dnrm2_batch_basic(void) {
    TEST_SUITE("dnrm2_batch_ basic");

    TEST_CASE("computes two contiguous batch norms");
    {
        int n = 2;
        int incx = 1;
        int batch_size = 2;
        double x[4] = {3.0, 4.0, 5.0, 12.0};
        double norms[2] = {0.0, 0.0};

        dnrm2_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 5.0, 1e-12, "batch0 norm");
        ASSERT_EQ_DBL(norms[1], 13.0, 1e-12, "batch1 norm");
    }

    TEST_CASE("supports non-unit increments per batch vector");
    {
        int n = 2;
        int incx = 2;
        int batch_size = 2;
        double x[8] = {3.0, 99.0, 4.0, 98.0, 5.0, 97.0, 12.0, 96.0};
        double norms[2] = {0.0, 0.0};

        dnrm2_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 5.0, 1e-12, "strided batch0 norm");
        ASSERT_EQ_DBL(norms[1], 13.0, 1e-12, "strided batch1 norm");
    }

    TEST_CASE("zero batch leaves outputs unchanged");
    {
        int n = 2;
        int incx = 1;
        int batch_size = 0;
        double x[2] = {3.0, 4.0};
        double norms[2] = {11.0, -7.0};

        dnrm2_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_DBL(norms[0], 11.0, 1e-12, "zero batch norm[0]");
        ASSERT_EQ_DBL(norms[1], -7.0, 1e-12, "zero batch norm[1]");
    }
}

int main(void) {
    srand(42);
    test_dnrm2_batch_basic();
    print_test_summary("dnrm2_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
