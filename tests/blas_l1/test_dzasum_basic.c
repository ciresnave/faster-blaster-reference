/* Individual test for dzasum_ (sum |Re|+|Im| for double complex vector) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern double dzasum_(int *n, const double _Complex *zx, int *incx);

static void test_dzasum_basic(void) {
    TEST_SUITE("dzasum_ basic");

    {
        TEST_CASE("dzasum([(3+4i)]) = |3|+|4| = 7.0");
        int n = 1, incx = 1;
        double _Complex zx[1] = {3.0 + 4.0 * _Complex_I};
        double result = dzasum_(&n, zx, &incx);
        ASSERT_EQ_DBL(result, 7.0, 1e-12, "dzasum([3+4i]) == 7");
    }

    {
        TEST_CASE("dzasum([(1+2i),(3+4i)]) = 1+2+3+4 = 10.0");
        int n = 2, incx = 1;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double result = dzasum_(&n, zx, &incx);
        ASSERT_EQ_DBL(result, 10.0, 1e-12, "dzasum([(1+2i),(3+4i)]) == 10");
    }
}

int main(void) {
    srand(42);
    test_dzasum_basic();
    print_test_summary("dzasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
