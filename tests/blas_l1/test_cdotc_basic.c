/* Individual test for cdotc_ (single complex dot conjugate) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern float _Complex cdotc_(int *n, const float _Complex *cx, int *incx, const float _Complex *cy, int *incy);

static void test_cdotc_basic(void) {
    TEST_SUITE("cdotc_ basic");

    {
        TEST_CASE("cdotc: conj(1+0i)*(2+3i) = 1*(2+3i) = 2+3i");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {2.0f + 3.0f * _Complex_I};
        float _Complex result = cdotc_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 2.0f + 3.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-6f, "cdotc(1+0i, 2+3i) == 2+3i");
    }

    {
        TEST_CASE("cdotc: conj(0+1i)*(0+1i) = (0-1i)*(0+1i) = 1+0i");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {0.0f + 1.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 1.0f * _Complex_I};
        float _Complex result = cdotc_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 1.0f + 0.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-6f, "cdotc(0+1i, 0+1i) == 1+0i");
    }
}

int main(void) {
    srand(42);
    test_cdotc_basic();
    print_test_summary("cdotc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
