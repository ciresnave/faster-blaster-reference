/* Individual test for zscal_ (double complex scale by complex scalar) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zscal_(int *n, const double _Complex *za, double _Complex *zx, int *incx);

static void test_zscal_basic(void) {
    TEST_SUITE("zscal_ basic");

    {
        TEST_CASE("scale [(1+0i),(0+1i)] by (3+0i)");
        int n = 2, incx = 1;
        double _Complex za = 3.0 + 0.0 * _Complex_I;
        double _Complex zx[2] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I};
        zscal_(&n, &za, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (3.0 + 0.0 * _Complex_I)) < 1e-12, "zx[0] == 3+0i");
        ASSERT_TRUE(cabs(zx[1] - (0.0 + 3.0 * _Complex_I)) < 1e-12, "zx[1] == 0+3i");
    }

    {
        TEST_CASE("scale [(2+2i)] by zero");
        int n = 1, incx = 1;
        double _Complex za = 0.0 + 0.0 * _Complex_I;
        double _Complex zx[1] = {2.0 + 2.0 * _Complex_I};
        zscal_(&n, &za, zx, &incx);
        ASSERT_TRUE(cabs(zx[0]) < 1e-12, "zx[0] == 0+0i after zero scale");
    }
}

int main(void) {
    srand(42);
    test_zscal_basic();
    print_test_summary("zscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
