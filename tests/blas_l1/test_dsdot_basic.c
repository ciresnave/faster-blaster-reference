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
}

int main(void) {
    srand(42);
    test_dsdot_basic();
    print_test_summary("dsdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
