/* Individual test for ccopy_ (single complex copy) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void ccopy_(int *n, const float _Complex *cx, int *incx, float _Complex *cy, int *incy);

static void test_ccopy_basic(void) {
    TEST_SUITE("ccopy_ basic");

    {
        TEST_CASE("copy 2 complex values unit stride");
        int n = 2, incx = 1, incy = 1;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        float _Complex cy[2] = {0.0f, 0.0f};
        ccopy_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6f, "cy[0] matches cx[0]");
        ASSERT_TRUE(cabsf(cy[1] - cx[1]) < 1e-6f, "cy[1] matches cx[1]");
    }

    {
        TEST_CASE("copy 1 complex value");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {-1.0f + 5.0f * _Complex_I};
        float _Complex cy[1] = {0.0f};
        ccopy_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6f, "cy[0] matches cx[0]");
    }
}

int main(void) {
    srand(42);
    test_ccopy_basic();
    print_test_summary("ccopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
