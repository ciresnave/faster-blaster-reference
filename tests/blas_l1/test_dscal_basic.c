/* Individual test for dscal_ (double float scale) */
#include "../test_common.h"
#include <stdio.h>

extern void dscal_(int *n, const double *da, double *dx, int *incx);

static void test_dscal_basic(void) {
    TEST_SUITE("dscal_ basic");

    {
        TEST_CASE("scale [1,2,3,4,5] by 2.0");
        int n = 5, incx = 1;
        double da = 2.0;
        double dx[5] = {1.0, 2.0, 3.0, 4.0, 5.0};
        dscal_(&n, &da, dx, &incx);
        double expected[5] = {2.0, 4.0, 6.0, 8.0, 10.0};
        ASSERT_TRUE(compare_double_array(dx, expected, 5, 1e-12), "dx scaled by 2");
    }

    {
        TEST_CASE("scale by negative scalar -1.0");
        int n = 3, incx = 1;
        double da = -1.0;
        double dx[3] = {1.0, -2.0, 3.0};
        dscal_(&n, &da, dx, &incx);
        double expected[3] = {-1.0, 2.0, -3.0};
        ASSERT_TRUE(compare_double_array(dx, expected, 3, 1e-12), "dx negated");
    }

    {
        TEST_CASE("IEEE sentinels scale predictably by one");
        int n = 4, incx = 1;
        double da = 1.0;
        double dx[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dscal_(&n, &da, dx, &incx);
        ASSERT_TRUE(compare_double_array_ieee(dx, expected, 4, 0.0), "dscal IEEE scale by one");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        double da = -3.0;
        double dx[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        dscal_(&n, &da, dx, &incx);
        ASSERT_TRUE(compare_double_array_ieee(dx, expected, 3, 0.0), "dscal zero length leaves vector unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        double da = 3.0;
        double dx[3] = {1.0, 99.0, -2.0};
        double expected[3] = {3.0, 99.0, -6.0};

        dscal_(&n, &da, dx, &incx);
        ASSERT_TRUE(compare_double_array(dx, expected, 3, 1e-12), "dscal negative stride scales reversed window");
    }

    {
        TEST_CASE("offset subset scaling uses only embedded window");
        int n = 3;
        int incx = 2;
        double da = -2.0;
        double dx[7] = {50.0, 1.0, 40.0, -2.0, 30.0, 3.0, 20.0};
        double expected[7] = {50.0, -2.0, 40.0, 4.0, 30.0, -6.0, 20.0};

        dscal_(&n, &da, &dx[1], &incx);
        ASSERT_TRUE(compare_double_array(dx, expected, 7, 1e-12), "dscal offset subset scales only embedded window");
    }
}

int main(void) {
    srand(42);
    test_dscal_basic();
    print_test_summary("dscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
