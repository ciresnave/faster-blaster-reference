/* Individual test for sscal_ (single float scale) */
#include "../test_common.h"
#include <stdio.h>

extern void sscal_(int *n, const float *sa, float *sx, int *incx);

static void test_sscal_basic(void) {
    TEST_SUITE("sscal_ basic");

    {
        TEST_CASE("scale [1,2,3,4,5] by 2.0f");
        int n = 5, incx = 1;
        float sa = 2.0f;
        float sx[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
        sscal_(&n, &sa, sx, &incx);
        float expected[5] = {2.0f, 4.0f, 6.0f, 8.0f, 10.0f};
        ASSERT_TRUE(compare_float_array(sx, expected, 5, 1e-6f), "sx scaled by 2");
    }

    {
        TEST_CASE("scale by zero scalar");
        int n = 4, incx = 1;
        float sa = 0.0f;
        float sx[4] = {1.0f, -2.0f, 3.0f, -4.0f};
        sscal_(&n, &sa, sx, &incx);
        float expected[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        ASSERT_TRUE(compare_float_array(sx, expected, 4, 1e-6f), "sx zeroed by scalar 0");
    }
}

int main(void) {
    srand(42);
    test_sscal_basic();
    print_test_summary("sscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
