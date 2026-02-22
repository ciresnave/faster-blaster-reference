/* Individual test for zdotu_ (double complex dot unconjugated) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern double _Complex zdotu_(int *n, const double _Complex *zx, int *incx, const double _Complex *zy, int *incy);

static void test_zdotu_basic(void) {
    TEST_SUITE("zdotu_ basic");

    {
        TEST_CASE("zdotu: (1+1i)*(1+1i) = 0+2i (no conjugate)");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex zy[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex result = zdotu_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 0.0 + 2.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-12, "zdotu(1+1i, 1+1i) == 0+2i");
    }

    {
        TEST_CASE("zdotu: (2+0i)*(3+4i) = 6+8i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex result = zdotu_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 6.0 + 8.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-12, "zdotu(2+0i, 3+4i) == 6+8i");
    }
}

int main(void) {
    srand(42);
    test_zdotu_basic();
    print_test_summary("zdotu_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
