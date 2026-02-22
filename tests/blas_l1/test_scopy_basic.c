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
}

int main(void) {
    srand(42);
    test_scopy_basic();
    print_test_summary("scopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
