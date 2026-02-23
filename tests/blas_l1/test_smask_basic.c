/* Individual test for smask_ */
#include "../test_common.h"
#include <stdio.h>

extern void smask_(const int *n, const float *x, const int *incx, const int *mask, float *y, const int *incy);

static void test_smask_basic(void) {
    TEST_CASE("smask: n=4, mask=[1,0,1,0]");
    {
        int n = 4, incx = 1, incy = 1;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        int mask[4] = {1, 0, 1, 0};
        float y[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float expected[4] = {1.0f, 0.0f, 3.0f, 0.0f};
        smask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "smask alternating mask mismatch");
    }

    TEST_CASE("smask: all masked in");
    {
        int n = 3, incx = 1, incy = 1;
        float x[3] = {5.0f, 6.0f, 7.0f};
        int mask[3] = {1, 1, 1};
        float y[3] = {0.0f, 0.0f, 0.0f};
        float expected[3] = {5.0f, 6.0f, 7.0f};
        smask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1e-6f), "smask all-ones mask mismatch");
    }

    TEST_CASE("smask: all masked out");
    {
        int n = 3, incx = 1, incy = 1;
        float x[3] = {5.0f, 6.0f, 7.0f};
        int mask[3] = {0, 0, 0};
        float y[3] = {9.0f, 9.0f, 9.0f};
        float expected[3] = {9.0f, 9.0f, 9.0f};
        smask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1e-6f), "smask all-zeros mask should not touch y");
    }
}

int main(void) {
    test_smask_basic();
    print_test_summary("smask_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
