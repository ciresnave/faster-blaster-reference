/* Individual test for csscal_ (single complex scale by real float scalar) */
#include "../test_common.h"
#include <stdio.h>

extern void csscal_(int *n, const float *sa, float _Complex *cx, int *incx);

static void test_csscal_basic(void) {
    TEST_SUITE("csscal_ basic");

    {
        TEST_CASE("scale [(1+2i),(3+4i)] by real 2.0f");
        int n = 2, incx = 1;
        float sa = 2.0f;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0] - (2.0f + 4.0f * _Complex_I)) < 1e-6f, "cx[0] == 2+4i");
        ASSERT_TRUE(cabsf(cx[1] - (6.0f + 8.0f * _Complex_I)) < 1e-6f, "cx[1] == 6+8i");
    }

    {
        TEST_CASE("scale by real 0.0f zeroes vector");
        int n = 2, incx = 1;
        float sa = 0.0f;
        float _Complex cx[2] = {3.0f + 4.0f * _Complex_I, -1.0f + 2.0f * _Complex_I};
        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0]) < 1e-6f, "cx[0] == 0+0i");
        ASSERT_TRUE(cabsf(cx[1]) < 1e-6f, "cx[1] == 0+0i");
    }

    {
        TEST_CASE("IEEE sentinels scale predictably by one");
        int n = 3, incx = 1;
        float sa = 1.0f;
        float _Complex cx[3] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex expected[3] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                      FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};

        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(compare_complex_float_array_ieee(cx, expected, 3, 0.0f), "csscal IEEE scale by one");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        float sa = -3.0F;
        float _Complex cx[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        float _Complex expected[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(compare_complex_float_array_ieee(cx, expected, 2, 0.0f),
                    "csscal zero length leaves vector unchanged");
    }

    {
        TEST_CASE("honors non-unit positive stride");
        int n = 2;
        int incx = 2;
        float sa = -2.0F;
        float _Complex cx[3] = {1.0f + 1.0f * _Complex_I, 9.0f + 9.0f * _Complex_I, 2.0f - 1.0f * _Complex_I};

        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0] - (-2.0f - 2.0f * _Complex_I)) < 1e-6f, "csscal scales first strided element");
        ASSERT_TRUE(cabsf(cx[1] - (9.0f + 9.0f * _Complex_I)) < 1e-6f, "csscal leaves guard element untouched");
        ASSERT_TRUE(cabsf(cx[2] - (-4.0f + 2.0f * _Complex_I)) < 1e-6f, "csscal scales second strided element");
    }

    {
        TEST_CASE("offset subset scaling uses only embedded window");
        int n = 3;
        int incx = 2;
        float sa = 0.5F;
        float _Complex cx[7] = {50.0f + 0.0f * _Complex_I, 1.0f + 2.0f * _Complex_I,  40.0f + 0.0f * _Complex_I,
                                3.0f + 4.0f * _Complex_I,  30.0f + 0.0f * _Complex_I, -2.0f + 6.0f * _Complex_I,
                                20.0f + 0.0f * _Complex_I};

        csscal_(&n, &sa, &cx[1], &incx);
        ASSERT_TRUE(cabsf(cx[1] - (0.5f + 1.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[3] - (1.5f + 2.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[5] - (-1.0f + 3.0f * _Complex_I)) < 1e-6f,
                    "csscal offset subset scales only embedded window");
        ASSERT_TRUE(cabsf(cx[0] - (50.0f + 0.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[2] - (40.0f + 0.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[4] - (30.0f + 0.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[6] - (20.0f + 0.0f * _Complex_I)) < 1e-6f,
                    "csscal offset subset leaves guard cells untouched");
    }
}

int main(void) {
    srand(42);
    test_csscal_basic();
    print_test_summary("csscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
