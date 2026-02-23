/* Individual test for zsum_ */
#include "../test_common.h"
#include <stdio.h>

extern double _Complex zsum_(const int *n, const double _Complex *x, const int *incx);

static void test_zsum_basic(void) {
    TEST_CASE("zsum: x=[1+1i, 2+2i, 3+3i] -> 6+6i");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I, 3.0 + 3.0 * _Complex_I};
        double _Complex result = zsum_(&n, x, &incx);
        double _Complex expected = 6.0 + 6.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zsum [1+1i, 2+2i, 3+3i] should return 6+6i");
    }

    TEST_CASE("zsum: n=0 -> 0+0i");
    {
        int n = 0, incx = 1;
        double _Complex x[1] = {5.0 + 5.0 * _Complex_I};
        double _Complex result = zsum_(&n, x, &incx);
        double _Complex expected = 0.0 + 0.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zsum n=0 should return 0+0i");
    }

    TEST_CASE("zsum: single element");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex result = zsum_(&n, x, &incx);
        double _Complex expected = 3.0 + 4.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zsum single element");
    }
}

int main(void) {
    test_zsum_basic();
    print_test_summary("zsum_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
