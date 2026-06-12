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

    {
        TEST_CASE("zero length quick return preserves bias term with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float sb = 2.5f;
        float sx[1] = {NAN};
        float sy[1] = {INFINITY};
        double result = sdsdot_(&n, &sb, sx, &incx, sy, &incy);

        ASSERT_EQ_DBL(result, 2.5, 1e-10, "sdsdot zero length == bias");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float sb = 1.0f;
        float sx[3] = {1.0f, 99.0f, 2.0f};
        float sy[3] = {4.0f, 77.0f, -1.0f};
        double result = sdsdot_(&n, &sb, sx, &incx, sy, &incy);

        ASSERT_EQ_DBL(result, 3.0, 1e-10, "sdsdot negative stride == 3");
    }

    {
        TEST_CASE("offset subset dot product uses only embedded windows");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float sb = -1.0f;
        float sx[5] = {99.0f, 1.0f, 77.0f, -2.0f, 55.0f};
        float sy[5] = {88.0f, 3.0f, 66.0f, 4.0f, 44.0f};
        double result = sdsdot_(&n, &sb, &sx[1], &incx, &sy[1], &incy);

        ASSERT_EQ_DBL(result, -6.0, 1e-10, "sdsdot offset subset == -6");
    }
}

int main(void) {
    srand(42);
    test_sdsdot_basic();
    print_test_summary("sdsdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
