/* Individual test for cdotu_ (single complex dot unconjugated) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern float _Complex cdotu_(int *n, const float _Complex *cx, int *incx, const float _Complex *cy, int *incy);

static void test_cdotu_basic(void) {
    TEST_SUITE("cdotu_ basic");

    {
        TEST_CASE("cdotu: (1+1i)*(1+1i) = 0+2i (no conjugate)");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 1.0f * _Complex_I};
        float _Complex cy[1] = {1.0f + 1.0f * _Complex_I};
        float _Complex result = cdotu_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 0.0f + 2.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-6f, "cdotu(1+1i, 1+1i) == 0+2i");
    }

    {
        TEST_CASE("cdotu: (1+0i)*(2+3i) = 2+3i");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {2.0f + 3.0f * _Complex_I};
        float _Complex result = cdotu_(&n, cx, &incx, cy, &incy);
        float _Complex expected = 2.0f + 3.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-6f, "cdotu(1+0i, 2+3i) == 2+3i");
    }
}

int main(void) {
    srand(42);
    test_cdotu_basic();
    print_test_summary("cdotu_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
