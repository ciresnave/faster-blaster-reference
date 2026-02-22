/* Individual test for zdscal_ (double complex scale by real double scalar) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zdscal_(int *n, const double *da, double _Complex *zx, int *incx);

static void test_zdscal_basic(void) {
    TEST_SUITE("zdscal_ basic");

    {
        TEST_CASE("scale [(1+2i),(3+4i)] by real 0.5");
        int n = 2, incx = 1;
        double da = 0.5;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (0.5 + 1.0 * _Complex_I)) < 1e-12, "zx[0] == 0.5+1i");
        ASSERT_TRUE(cabs(zx[1] - (1.5 + 2.0 * _Complex_I)) < 1e-12, "zx[1] == 1.5+2i");
    }

    {
        TEST_CASE("scale by real 1.0 (identity)");
        int n = 1, incx = 1;
        double da = 1.0;
        double _Complex zx[1] = {7.0 + 3.0 * _Complex_I};
        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (7.0 + 3.0 * _Complex_I)) < 1e-12, "zx[0] unchanged == 7+3i");
    }
}

int main(void) {
    srand(42);
    test_zdscal_basic();
    print_test_summary("zdscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
