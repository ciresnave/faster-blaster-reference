/* Test for snorm_batch_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void snorm_batch_(int *n, float *x, int *incx, int *batch_size, float *norms);

static void test_snorm_batch_basic(void) {
    TEST_SUITE("snorm_batch_ basic");

    TEST_CASE("computes two contiguous batch infinity norms");
    {
        int n = 3;
        int incx = 1;
        int batch_size = 2;
        float x[6] = {1.0f, -5.0f, 3.0f, -4.0f, 2.0f, -6.0f};
        float norms[2] = {0.0f, 0.0f};

        snorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_FLT(norms[0], 5.0f, 1e-6f, "batch0 norm");
        ASSERT_EQ_FLT(norms[1], 6.0f, 1e-6f, "batch1 norm");
    }

    TEST_CASE("supports non-unit increments per batch vector");
    {
        int n = 2;
        int incx = 2;
        int batch_size = 2;
        float x[8] = {1.0f, 99.0f, -5.0f, 98.0f, -4.0f, 97.0f, 2.0f, 96.0f};
        float norms[2] = {0.0f, 0.0f};

        snorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_FLT(norms[0], 5.0f, 1e-6f, "strided batch0 norm");
        ASSERT_EQ_FLT(norms[1], 4.0f, 1e-6f, "strided batch1 norm");
    }

    TEST_CASE("zero batch leaves outputs unchanged");
    {
        int n = 2;
        int incx = 1;
        int batch_size = 0;
        float x[2] = {1.0f, -5.0f};
        float norms[2] = {11.0f, -7.0f};

        snorm_batch_(&n, x, &incx, &batch_size, norms);
        ASSERT_EQ_FLT(norms[0], 11.0f, 1e-6f, "zero batch norm[0]");
        ASSERT_EQ_FLT(norms[1], -7.0f, 1e-6f, "zero batch norm[1]");
    }
}

int main(void) {
    srand(42);
    test_snorm_batch_basic();
    print_test_summary("snorm_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
