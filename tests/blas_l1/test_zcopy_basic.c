/* Individual test for zcopy_ (double complex copy) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zcopy_(int *n, const double _Complex *zx, int *incx, double _Complex *zy, int *incy);

static void test_zcopy_basic(void) {
    TEST_SUITE("zcopy_ basic");

    {
        TEST_CASE("copy 2 double complex values unit stride");
        int n = 2, incx = 1, incy = 1;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex zy[2] = {0.0, 0.0};
        zcopy_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "zy[0] matches zx[0]");
        ASSERT_TRUE(cabs(zy[1] - zx[1]) < 1e-12, "zy[1] matches zx[1]");
    }

    {
        TEST_CASE("copy 1 double complex value");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {-5.0 + 12.0 * _Complex_I};
        double _Complex zy[1] = {0.0};
        zcopy_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "zy[0] matches zx[0]");
    }
}

int main(void) {
    srand(42);
    test_zcopy_basic();
    print_test_summary("zcopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
