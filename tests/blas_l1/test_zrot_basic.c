/* Individual test for zrot_ (double complex Givens rotation, real c and complex s) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c, const double _Complex *s);

static void test_zrot_basic(void) {
    TEST_SUITE("zrot_ basic");

    {
        TEST_CASE("zrot: identity c=1, s=(0+0i) leaves x unchanged");
        int n = 2, incx = 1, incy = 1;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex zy[2] = {5.0 + 6.0 * _Complex_I, 7.0 + 8.0 * _Complex_I};
        double c = 1.0;
        double _Complex s = 0.0 + 0.0 * _Complex_I;
        double _Complex orig_zx0 = zx[0], orig_zx1 = zx[1];
        zrot_(&n, zx, &incx, zy, &incy, &c, &s);
        ASSERT_TRUE(cabs(zx[0] - orig_zx0) < 1e-12, "zx[0] unchanged with identity");
        ASSERT_TRUE(cabs(zx[1] - orig_zx1) < 1e-12, "zx[1] unchanged with identity");
    }

    {
        TEST_CASE("zrot: c=0, s=(1+0i): x' = s*y");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex zy[1] = {4.0 + 5.0 * _Complex_I};
        double c = 0.0;
        double _Complex s = 1.0 + 0.0 * _Complex_I;
        double _Complex expected_zx = 4.0 + 5.0 * _Complex_I;
        zrot_(&n, zx, &incx, zy, &incy, &c, &s);
        ASSERT_TRUE(cabs(zx[0] - expected_zx) < 1e-12, "zx[0] == 4+5i");
    }
}

int main(void) {
    srand(42);
    test_zrot_basic();
    print_test_summary("zrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
