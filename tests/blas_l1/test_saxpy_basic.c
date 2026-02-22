/* Individual test for saxpy_ (single-precision AXPY) */
#include "../test_common.h"
#include <stdio.h>

extern void saxpy_(int *n, float *sa, float *sx, int *incx, float *sy, int *incy);

static void test_saxpy_basic(void) {
    TEST_SUITE("saxpy_ basic");

    TEST_CASE("y = 2*x + y, unit stride");
    {
        int n = 4, incx = 1, incy = 1;
        float alpha = 2.0f;
        float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[] = {7.0f, 10.0f, 13.0f, 16.0f};
        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "saxpy basic result");
    }

    TEST_CASE("y += x (alpha=1)");
    {
        int n = 3, incx = 1, incy = 1;
        float alpha = 1.0f;
        float x[] = {1.0f, -1.0f, 2.0f};
        float y[] = {3.0f, 4.0f, 5.0f};
        float expected[] = {4.0f, 3.0f, 7.0f};
        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "saxpy alpha=1");
    }

    TEST_CASE("alpha=0 leaves y unchanged");
    {
        int n = 3, incx = 1, incy = 1;
        float alpha = 0.0f;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {4.0f, 5.0f, 6.0f};
        float expected[] = {4.0f, 5.0f, 6.0f};
        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "saxpy alpha=0");
    }
}

int main(void) {
    srand(42);
    test_saxpy_basic();
    print_test_summary("saxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
