/* Deterministic tests for srscl_. */
#include "../test_common.h"

extern void srscl_(int *n, float *alpha, float *x, int *incx);

static void test_srscl_basic(void) {
    TEST_SUITE("srscl_ basic");

    TEST_CASE("Rescales a contiguous float vector");
    {
        int n = 3;
        float alpha = 2.0F;
        float x[3] = {2.0F, -4.0F, 8.0F};
        int incx = 1;

        srscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-6F, "srscl_ scales x(1)");
        ASSERT_EQ_FLT(x[1], -2.0F, 1.0e-6F, "srscl_ scales x(2)");
        ASSERT_EQ_FLT(x[2], 4.0F, 1.0e-6F, "srscl_ scales x(3)");
    }

    TEST_CASE("Rescales a strided float vector without overflow");
    {
        int n = 3;
        float alpha = 1.0e-30F;
        float x[5] = {1.0e-30F, 99.0F, -2.0e-30F, 77.0F, 3.0e-30F};
        int incx = 2;

        srscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "srscl_ scales strided x(1)");
        ASSERT_EQ_FLT(x[2], -2.0F, 1.0e-5F, "srscl_ scales strided x(2)");
        ASSERT_EQ_FLT(x[4], 3.0F, 1.0e-5F, "srscl_ scales strided x(3)");
        ASSERT_EQ_FLT(x[1], 99.0F, 0.0F, "srscl_ leaves padding entry 1");
        ASSERT_EQ_FLT(x[3], 77.0F, 0.0F, "srscl_ leaves padding entry 2");
    }
}

int main(void) {
    srand(42);
    test_srscl_basic();
    print_test_summary("srscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
