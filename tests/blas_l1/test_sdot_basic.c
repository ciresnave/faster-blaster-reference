/* Individual test for sdot_ (single float dot product) */
#include "../test_common.h"
#include <stdio.h>

extern float sdot_(int *n, float *sx, int *incx, float *sy, int *incy);

static void test_sdot_basic(void) {
    TEST_SUITE("sdot_ basic");

    {
        TEST_CASE("[1,2,3] . [1,1,1] = 6.0f");
        int n = 3, incx = 1, incy = 1;
        float sx[3] = {1.0f, 2.0f, 3.0f};
        float sy[3] = {1.0f, 1.0f, 1.0f};
        float result = sdot_(&n, sx, &incx, sy, &incy);
        ASSERT_EQ_FLT(result, 6.0f, 1e-6f, "sdot([1,2,3],[1,1,1]) == 6");
    }

    {
        TEST_CASE("[1,2,3,4] . [2,3,4,5] = 40.0f");
        int n = 4, incx = 1, incy = 1;
        float sx[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float sy[4] = {2.0f, 3.0f, 4.0f, 5.0f};
        float result = sdot_(&n, sx, &incx, sy, &incy);
        ASSERT_EQ_FLT(result, 40.0f, 1e-5f, "sdot([1,2,3,4],[2,3,4,5]) == 40");
    }
}

int main(void) {
    srand(42);
    test_sdot_basic();
    print_test_summary("sdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
