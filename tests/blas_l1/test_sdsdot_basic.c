/* Individual test for sdsdot_ (single precision biased dot product) */
#include "../test_common.h"
#include <stdio.h>

extern double sdsdot_(int *n, const float *sb, const float *sx, int *incx, const float *sy, int *incy);

static void test_sdsdot_basic(void) {
    TEST_SUITE("sdsdot_ basic");

    {
        TEST_CASE("sb=0, x=[1,2], y=[3,4] -> 0 + (1*3+2*4) = 11.0");
        int n = 2, incx = 1, incy = 1;
        float sb = 0.0f;
        float sx[2] = {1.0f, 2.0f};
        float sy[2] = {3.0f, 4.0f};
        double result = sdsdot_(&n, &sb, sx, &incx, sy, &incy);
        ASSERT_EQ_DBL(result, 11.0, 1e-10, "sdsdot(0, [1,2], [3,4]) == 11");
    }

    {
        TEST_CASE("sb=5, x=[1,2], y=[3,4] -> 5 + 11 = 16.0");
        int n = 2, incx = 1, incy = 1;
        float sb = 5.0f;
        float sx[2] = {1.0f, 2.0f};
        float sy[2] = {3.0f, 4.0f};
        double result = sdsdot_(&n, &sb, sx, &incx, sy, &incy);
        ASSERT_EQ_DBL(result, 16.0, 1e-10, "sdsdot(5, [1,2], [3,4]) == 16");
    }
}

int main(void) {
    srand(42);
    test_sdsdot_basic();
    print_test_summary("sdsdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
