/* Individual test for dcopy_ (double float copy) */
#include "../test_common.h"
#include <stdio.h>

extern void dcopy_(int *n, const double *dx, int *incx, double *dy, int *incy);

static void test_dcopy_basic(void) {
    TEST_SUITE("dcopy_ basic");

    {
        TEST_CASE("unit stride copy n=4");
        int n = 4, incx = 1, incy = 1;
        double dx[4] = {1.0, 2.0, 3.0, 4.0};
        double dy[4] = {0.0, 0.0, 0.0, 0.0};
        dcopy_(&n, dx, &incx, dy, &incy);
        double expected[4] = {1.0, 2.0, 3.0, 4.0};
        ASSERT_TRUE(compare_double_array(dy, expected, 4, 1e-12), "dy matches dx after copy");
    }

    {
        TEST_CASE("stride-2 copy n=3");
        int n = 3, incx = 2, incy = 1;
        double dx[6] = {1.0, 99.0, 2.0, 99.0, 3.0, 99.0};
        double dy[3] = {0.0, 0.0, 0.0};
        dcopy_(&n, dx, &incx, dy, &incy);
        double expected[3] = {1.0, 2.0, 3.0};
        ASSERT_TRUE(compare_double_array(dy, expected, 3, 1e-12), "stride-2 copy selects correct elements");
    }
}

int main(void) {
    srand(42);
    test_dcopy_basic();
    print_test_summary("dcopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
