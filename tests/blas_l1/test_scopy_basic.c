/* Individual test for scopy_ (single float copy) */
#include "../test_common.h"
#include <stdio.h>

extern void scopy_(int *n, const float *sx, int *incx, float *sy, int *incy);

static void test_scopy_basic(void) {
    TEST_SUITE("scopy_ basic");

    {
        TEST_CASE("unit stride copy n=4");
        int n = 4, incx = 1, incy = 1;
        float sx[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float sy[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        scopy_(&n, sx, &incx, sy, &incy);
        float expected[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        ASSERT_TRUE(compare_float_array(sy, expected, 4, 1e-6f), "sy matches sx after copy");
    }

    {
        TEST_CASE("stride-2 copy n=3");
        int n = 3, incx = 2, incy = 1;
        float sx[6] = {1.0f, 99.0f, 2.0f, 99.0f, 3.0f, 99.0f};
        float sy[3] = {0.0f, 0.0f, 0.0f};
        scopy_(&n, sx, &incx, sy, &incy);
        float expected[3] = {1.0f, 2.0f, 3.0f};
        ASSERT_TRUE(compare_float_array(sy, expected, 3, 1e-6f), "stride-2 copy selects correct elements");
    }

    {
        TEST_CASE("IEEE sentinels copy exactly");
        int n = 4, incx = 1, incy = 1;
        float sx[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};
        float sy[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float expected[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};

        scopy_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array_ieee(sy, expected, 4, 0.0f), "scopy IEEE copy");
    }

    {
        TEST_CASE("zero length quick return leaves destination unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float sx[1] = {9.0f};
        float sy[3] = {NAN, -0.0f, INFINITY};
        float expected[3] = {NAN, -0.0f, INFINITY};

        scopy_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array_ieee(sy, expected, 3, 0.0f), "scopy zero-length quick return");
    }

    {
        TEST_CASE("negative strides copy reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float sx[3] = {1.0f, 99.0f, 2.0f};
        float sy[3] = {0.0f, 77.0f, 0.0f};
        float expected[3] = {1.0f, 77.0f, 2.0f};

        scopy_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array(sy, expected, 3, 1e-6f), "scopy negative stride");
    }

    {
        TEST_CASE("offset window copies only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        float sx[5] = {99.0f, 1.0f, 77.0f, 2.0f, 55.0f};
        float sy[5] = {88.0f, 0.0f, 66.0f, 0.0f, 44.0f};
        float expected[5] = {88.0f, 1.0f, 66.0f, 2.0f, 44.0f};

        scopy_(&n, &sx[1], &incx, &sy[1], &incy);
        ASSERT_TRUE(compare_float_array(sy, expected, 5, 1e-6f), "scopy offset window");
    }
}

int main(void) {
    srand(42);
    test_scopy_basic();
    print_test_summary("scopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
