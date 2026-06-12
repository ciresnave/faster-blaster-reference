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

    {
        TEST_CASE("IEEE sentinels scale predictably by one");
        int n = 4, incx = 1;
        float sa = 1.0f;
        float sx[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0f, INFINITY, FLT_TRUE_MIN};

        sscal_(&n, &sa, sx, &incx);
        ASSERT_TRUE(compare_float_array_ieee(sx, expected, 4, 0.0f), "sscal IEEE scale by one");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        float sa = -3.0F;
        float sx[3] = {NAN, -0.0F, INFINITY};
        float expected[3] = {NAN, -0.0F, INFINITY};

        sscal_(&n, &sa, sx, &incx);
        ASSERT_TRUE(compare_float_array_ieee(sx, expected, 3, 0.0F), "sscal zero length leaves vector unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        float sa = 3.0F;
        float sx[3] = {1.0F, 99.0F, -2.0F};
        float expected[3] = {3.0F, 99.0F, -6.0F};

        sscal_(&n, &sa, sx, &incx);
        ASSERT_TRUE(compare_float_array(sx, expected, 3, 1e-6F), "sscal negative stride scales reversed window");
    }

    {
        TEST_CASE("offset subset scaling uses only embedded window");
        int n = 3;
        int incx = 2;
        float sa = -2.0F;
        float sx[7] = {50.0F, 1.0F, 40.0F, -2.0F, 30.0F, 3.0F, 20.0F};
        float expected[7] = {50.0F, -2.0F, 40.0F, 4.0F, 30.0F, -6.0F, 20.0F};

        sscal_(&n, &sa, &sx[1], &incx);
        ASSERT_TRUE(compare_float_array(sx, expected, 7, 1e-6F), "sscal offset subset scales only embedded window");
    }
}

int main(void) {
    srand(42);
    test_sscal_basic();
    print_test_summary("sscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
