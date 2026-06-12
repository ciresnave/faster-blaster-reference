/* Deterministic tests for drscl_. */
#include "../test_common.h"

extern void drscl_(int *n, double *alpha, double *x, int *incx);

static void test_drscl_basic(void) {
    TEST_SUITE("drscl_ basic");

    TEST_CASE("Rescales a contiguous double vector");
    {
        int n = 3;
        double alpha = 4.0;
        double x[3] = {6.0, -10.0, 14.0};
        int incx = 1;

        drscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(x[0], 1.5, 1.0e-12, "drscl_ scales x(1)");
        ASSERT_EQ_DBL(x[1], -2.5, 1.0e-12, "drscl_ scales x(2)");
        ASSERT_EQ_DBL(x[2], 3.5, 1.0e-12, "drscl_ scales x(3)");
    }

    TEST_CASE("Rescales a strided double vector without overflow");
    {
        int n = 3;
        double alpha = 1.0e-300;
        double x[5] = {1.0e-300, 10.0, -2.0e-300, 20.0, 3.0e-300};
        int incx = 2;

        drscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "drscl_ scales strided x(1)");
        ASSERT_EQ_DBL(x[2], -2.0, 1.0e-12, "drscl_ scales strided x(2)");
        ASSERT_EQ_DBL(x[4], 3.0, 1.0e-12, "drscl_ scales strided x(3)");
        ASSERT_EQ_DBL(x[1], 10.0, 0.0, "drscl_ leaves padding entry 1");
        ASSERT_EQ_DBL(x[3], 20.0, 0.0, "drscl_ leaves padding entry 2");
    }
}

int main(void) {
    srand(42);
    test_drscl_basic();
    print_test_summary("drscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
