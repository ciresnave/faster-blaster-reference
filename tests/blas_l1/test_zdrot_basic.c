/* Individual test for zdrot_ (real Givens rotation applied to double complex vectors) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zdrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c, const double *s);

static void test_zdrot_basic(void) {
    TEST_SUITE("zdrot_ basic");

    {
        TEST_CASE("zdrot: x=[(2+0i)], y=[(0+0i)], c=0.6, s=0.8 -> x'=[(1.2+0i)], y'=[(-1.6+0i)]");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {0.0 + 0.0 * _Complex_I};
        double c = 0.6, s = 0.8;
        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);
        ASSERT_TRUE(cabs(zx[0] - (1.2 + 0.0 * _Complex_I)) < 1e-12, "zx[0] == 1.2+0i");
        ASSERT_TRUE(cabs(zy[0] - (-1.6 + 0.0 * _Complex_I)) < 1e-12, "zy[0] == -1.6+0i");
    }

    {
        TEST_CASE("zdrot: identity rotation c=1, s=0 leaves unchanged");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex zy[1] = {1.0 + 2.0 * _Complex_I};
        double c = 1.0, s = 0.0;
        double _Complex orig_zx = zx[0], orig_zy = zy[0];
        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);
        ASSERT_TRUE(cabs(zx[0] - orig_zx) < 1e-12, "zx unchanged with identity");
        ASSERT_TRUE(cabs(zy[0] - orig_zy) < 1e-12, "zy unchanged with identity");
    }
}

int main(void) {
    srand(42);
    test_zdrot_basic();
    print_test_summary("zdrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
