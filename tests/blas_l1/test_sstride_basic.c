/* Individual test for sstride_ */
#include "../test_common.h"
#include <stdio.h>

extern void sstride_(const int *n, const float *alpha, const float *x, const int *incx, float *y, const int *incy,
                     const int *stride);

static void test_sstride_basic(void) {
    TEST_CASE("sstride: n=2, alpha=1.0, stride=2 -> y=[6,8,10,12]");
    {
        int n = 2, incx = 1, incy = 1, stride = 2;
        float alpha = 1.0f;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[4] = {6.0f, 8.0f, 10.0f, 12.0f};
        sstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "sstride stride=2 result mismatch");
    }

    TEST_CASE("sstride: n=3, alpha=2.0, stride=1");
    {
        int n = 3, incx = 1, incy = 1, stride = 1;
        float alpha = 2.0f;
        float x[3] = {1.0f, 2.0f, 3.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        float expected[3] = {2.0f, 4.0f, 6.0f};
        sstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1e-6f), "sstride stride=1 result mismatch");
    }

    TEST_CASE("sstride: n=2, alpha=0.0, stride=2 -> y unchanged");
    {
        int n = 2, incx = 1, incy = 1, stride = 2;
        float alpha = 0.0f;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        sstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "sstride alpha=0 y unchanged");
    }
}

int main(void) {
    test_sstride_basic();
    print_test_summary("sstride_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
