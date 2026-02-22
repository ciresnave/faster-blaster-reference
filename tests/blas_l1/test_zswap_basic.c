/* Individual test for zswap_ (double complex swap) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zswap_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy);

static void test_zswap_basic(void) {
    TEST_SUITE("zswap_ basic");

    {
        TEST_CASE("swap 2 double complex elements");
        int n = 2, incx = 1, incy = 1;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex zy[2] = {5.0 + 6.0 * _Complex_I, 7.0 + 8.0 * _Complex_I};
        double _Complex orig_zx0 = zx[0], orig_zx1 = zx[1];
        double _Complex orig_zy0 = zy[0], orig_zy1 = zy[1];
        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zx[0] - orig_zy0) < 1e-12, "zx[0] now holds original zy[0]");
        ASSERT_TRUE(cabs(zx[1] - orig_zy1) < 1e-12, "zx[1] now holds original zy[1]");
        ASSERT_TRUE(cabs(zy[0] - orig_zx0) < 1e-12, "zy[0] now holds original zx[0]");
        ASSERT_TRUE(cabs(zy[1] - orig_zx1) < 1e-12, "zy[1] now holds original zx[1]");
    }

    {
        TEST_CASE("swap single double complex element");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex zy[1] = {4.0 + 5.0 * _Complex_I};
        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zx[0] - (4.0 + 5.0 * _Complex_I)) < 1e-12, "zx[0] == 4+5i");
        ASSERT_TRUE(cabs(zy[0] - (2.0 + 3.0 * _Complex_I)) < 1e-12, "zy[0] == 2+3i");
    }
}

int main(void) {
    srand(42);
    test_zswap_basic();
    print_test_summary("zswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
