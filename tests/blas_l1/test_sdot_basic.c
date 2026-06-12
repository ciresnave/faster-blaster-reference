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

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float sx[1] = {NAN};
        float sy[1] = {INFINITY};
        float result = sdot_(&n, sx, &incx, sy, &incy);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "sdot zero length == 0");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float sx[3] = {1.0f, 99.0f, 2.0f};
        float sy[3] = {4.0f, 77.0f, -1.0f};
        float result = sdot_(&n, sx, &incx, sy, &incy);

        ASSERT_EQ_FLT(result, 2.0f, 1e-6f, "sdot negative stride == 2");
    }

    {
        TEST_CASE("offset subset dot product uses only embedded windows");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float sx[5] = {99.0f, 1.0f, 77.0f, -2.0f, 55.0f};
        float sy[5] = {88.0f, 3.0f, 66.0f, 4.0f, 44.0f};
        float result = sdot_(&n, &sx[1], &incx, &sy[1], &incy);

        ASSERT_EQ_FLT(result, -5.0f, 1e-6f, "sdot offset subset == -5");
    }
}

int main(void) {
    srand(42);
    test_sdot_basic();
    print_test_summary("sdot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
