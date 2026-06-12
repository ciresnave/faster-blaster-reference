/* Individual test for dsdot_ (double precision dot of single precision inputs) */
#include "../test_common.h"
#include <stdio.h>

extern double dsdot_(int *n, const float *sx, int *incx, const float *sy, int *incy);

static void test_dsdot_basic(void) {
    TEST_SUITE("dsdot_ basic");

    {
        TEST_CASE("[1.0f,2.0f,3.0f] . [1.0f,1.0f,1.0f] = 6.0 (double)");
        int n = 3, incx = 1, incy = 1;
        float sx[3] = {1.0f, 2.0f, 3.0f};
        float sy[3] = {1.0f, 1.0f, 1.0f};
        double result = dsdot_(&n, sx, &incx, sy, &incy);
        ASSERT_EQ_DBL(result, 6.0, 1e-12, "dsdot([1,2,3],[1,1,1]) == 6.0");
    }

    {
        TEST_CASE("[3.0f,4.0f] . [3.0f,4.0f] = 25.0 (double)");
        int n = 2, incx = 1, incy = 1;
        float sx[2] = {3.0f, 4.0f};
        float sy[2] = {3.0f, 4.0f};
        double result = dsdot_(&n, sx, &incx, sy, &incy);
        ASSERT_EQ_DBL(result, 25.0, 1e-12, "dsdot([3,4],[3,4]) == 25.0");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float sx[1] = {NAN};
        float sy[1] = {INFINITY};
        double result = dsdot_(&n, sx, &incx, sy, &incy);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dsdot zero length == 0");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float sx[3] = {1.0f, 99.0f, 2.0f};
        float sy[3] = {4.0f, 77.0f, -1.0f};
        double result = dsdot_(&n, sx, &incx, sy, &incy);

        ASSERT_EQ_DBL(result, 2.0, 1e-12, "dsdot negative stride == 2");
    }

    {
        TEST_CASE("offset subset dot product uses only embedded windows");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float sx[5] = {99.0f, 1.0f, 77.0f, -2.0f, 55.0f};
        float sy[5] = {88.0f, 3.0f, 66.0f, 4.0f, 44.0f};
        double result = dsdot_(&n, &sx[1], &incx, &sy[1], &incy);

        ASSERT_EQ_DBL(result, -5.0, 1e-12, "dsdot offset subset == -5");
    }
}

int main(void) {
    srand(42);
    test_dsdot_basic();
    print_test_summary("dsdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
