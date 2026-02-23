/* Individual test for drange_ */
#include "../test_common.h"
#include <stdio.h>

extern void drange_(const int *n, const double *start, const double *step, double *x);

static void test_drange_basic(void) {
    TEST_CASE("drange: n=4, start=1.0, step=2.0 -> [1,3,5,7]");
    {
        int n = 4;
        double start = 1.0, step = 2.0;
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double expected[4] = {1.0, 3.0, 5.0, 7.0};
        drange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_double_array(x, expected, 4, 1e-10), "drange [1,3,5,7] mismatch");
    }

    TEST_CASE("drange: n=3, start=0.0, step=0.5 -> [0, 0.5, 1.0]");
    {
        int n = 3;
        double start = 0.0, step = 0.5;
        double x[3] = {0.0, 0.0, 0.0};
        double expected[3] = {0.0, 0.5, 1.0};
        drange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_double_array(x, expected, 3, 1e-10), "drange [0, 0.5, 1.0] mismatch");
    }

    TEST_CASE("drange: n=1");
    {
        int n = 1;
        double start = 5.0, step = 3.0;
        double x[1] = {0.0};
        double expected[1] = {5.0};
        drange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_double_array(x, expected, 1, 1e-10), "drange single element");
    }
}

int main(void) {
    test_drange_basic();
    print_test_summary("drange_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
