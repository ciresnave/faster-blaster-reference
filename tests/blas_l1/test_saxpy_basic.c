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

    TEST_CASE("special IEEE values propagate elementwise");
    {
        int n = 4, incx = 1, incy = 1;
        float alpha = 1.0f;
        float x[] = {NAN, INFINITY, -INFINITY, FLT_TRUE_MIN};
        float y[] = {1.0f, -2.0f, 3.0f, 0.0f};
        float expected[] = {NAN, INFINITY, -INFINITY, FLT_TRUE_MIN};

        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, n, 0.0f), "saxpy IEEE propagation");
    }

    TEST_CASE("zero length quick return leaves y unchanged");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        float alpha = 1.5f;
        float x[] = {9.0f};
        float y[] = {NAN, -0.0f, INFINITY};
        float expected[] = {NAN, -0.0f, INFINITY};

        saxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0f), "saxpy zero-length quick return");
    }

    TEST_CASE("offset window updates only the embedded subset");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        float alpha = -0.5f;
        float x[] = {99.0f, 1.0f, 77.0f, -2.0f, 55.0f};
        float y[] = {88.0f, 4.0f, 66.0f, -1.0f, 44.0f};
        float expected[] = {88.0f, 3.5f, 66.0f, 0.0f, 44.0f};

        saxpy_(&n, &alpha, &x[1], &incx, &y[1], &incy);
        ASSERT_TRUE(compare_float_array(y, expected, 5, 1e-6f), "saxpy offset window");
    }
}

int main(void) {
    srand(42);
    test_saxpy_basic();
    print_test_summary("saxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
