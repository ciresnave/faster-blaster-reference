/* Individual test for zrange_ */
#include "../test_common.h"
#include <stdio.h>

extern void zrange_(const int *n, const double _Complex *start, const double _Complex *step, double _Complex *x);

static void test_zrange_basic(void) {
    TEST_CASE("zrange: n=3, start=1+0i, step=0+1i -> [1+0i, 1+1i, 1+2i]");
    {
        int n = 3;
        double _Complex start = 1.0 + 0.0 * _Complex_I;
        double _Complex step = 0.0 + 1.0 * _Complex_I;
        double _Complex x[3] = {0.0, 0.0, 0.0};
        zrange_(&n, &start, &step, x);
        ASSERT_TRUE(cabs(x[0] - (1.0 + 0.0 * _Complex_I)) < 1e-10, "zrange x[0] mismatch");
        ASSERT_TRUE(cabs(x[1] - (1.0 + 1.0 * _Complex_I)) < 1e-10, "zrange x[1] mismatch");
        ASSERT_TRUE(cabs(x[2] - (1.0 + 2.0 * _Complex_I)) < 1e-10, "zrange x[2] mismatch");
    }

    TEST_CASE("zrange: n=3, start=0+0i, step=1+1i -> [0+0i, 1+1i, 2+2i]");
    {
        int n = 3;
        double _Complex start = 0.0 + 0.0 * _Complex_I;
        double _Complex step = 1.0 + 1.0 * _Complex_I;
        double _Complex x[3] = {0.0, 0.0, 0.0};
        zrange_(&n, &start, &step, x);
        ASSERT_TRUE(cabs(x[0] - (0.0 + 0.0 * _Complex_I)) < 1e-10, "zrange x[0] zero mismatch");
        ASSERT_TRUE(cabs(x[1] - (1.0 + 1.0 * _Complex_I)) < 1e-10, "zrange x[1] mismatch");
        ASSERT_TRUE(cabs(x[2] - (2.0 + 2.0 * _Complex_I)) < 1e-10, "zrange x[2] mismatch");
    }

    TEST_CASE("zrange: n=1");
    {
        int n = 1;
        double _Complex start = 3.0 + 4.0 * _Complex_I;
        double _Complex step = 1.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {0.0};
        zrange_(&n, &start, &step, x);
        ASSERT_TRUE(cabs(x[0] - (3.0 + 4.0 * _Complex_I)) < 1e-10, "zrange single element");
    }
}

int main(void) {
    test_zrange_basic();
    print_test_summary("zrange_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
