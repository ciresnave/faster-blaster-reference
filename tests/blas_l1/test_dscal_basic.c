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
}

int main(void) {
    srand(42);
    test_dscal_basic();
    print_test_summary("dscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
