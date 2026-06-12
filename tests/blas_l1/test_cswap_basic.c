/* Individual test for cswap_ (single complex swap) */
#include "../test_common.h"
#include <stdio.h>

extern void cswap_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy);

static void test_cswap_basic(void) {
    TEST_SUITE("cswap_ basic");

    {
        TEST_CASE("swap 2 complex elements");
        int n = 2, incx = 1, incy = 1;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        float _Complex cy[2] = {5.0f + 6.0f * _Complex_I, 7.0f + 8.0f * _Complex_I};
        float _Complex orig_cx0 = cx[0], orig_cx1 = cx[1];
        float _Complex orig_cy0 = cy[0], orig_cy1 = cy[1];
        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cx[0] - orig_cy0) < 1e-6f, "cx[0] now holds original cy[0]");
        ASSERT_TRUE(cabsf(cx[1] - orig_cy1) < 1e-6f, "cx[1] now holds original cy[1]");
        ASSERT_TRUE(cabsf(cy[0] - orig_cx0) < 1e-6f, "cy[0] now holds original cx[0]");
        ASSERT_TRUE(cabsf(cy[1] - orig_cx1) < 1e-6f, "cy[1] now holds original cx[1]");
    }

    {
        TEST_CASE("swap single complex element");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 1.0f * _Complex_I};
        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cx[0] - (0.0f + 1.0f * _Complex_I)) < 1e-6f, "cx[0] == 0+1i");
        ASSERT_TRUE(cabsf(cy[0] - (1.0f + 0.0f * _Complex_I)) < 1e-6f, "cy[0] == 1+0i");
    }

    {
        TEST_CASE("IEEE sentinels swap exactly");
        int n = 2, incx = 1, incy = 1;
        float _Complex cx[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        float _Complex cy[2] = {-INFINITY + (0.0f * _Complex_I), FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex expx[2] = {-INFINITY + (0.0f * _Complex_I), FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex expy[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(compare_complex_float_array_ieee(cx, expx, 2, 0.0f), "cswap IEEE x");
        ASSERT_TRUE(compare_complex_float_array_ieee(cy, expy, 2, 0.0f), "cswap IEEE y");
    }

    {
        TEST_CASE("zero length quick return leaves vectors unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float _Complex cx[2] = {NAN - (0.0f * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        float _Complex cy[2] = {-INFINITY + (0.0f * _Complex_I), FLT_TRUE_MIN - (FLT_TRUE_MIN * _Complex_I)};
        float _Complex expx[2] = {cx[0], cx[1]};
        float _Complex expy[2] = {cy[0], cy[1]};

        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(compare_complex_float_array_ieee(cx, expx, 2, 0.0f), "cswap zero length leaves x unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(cy, expy, 2, 0.0f), "cswap zero length leaves y unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float _Complex cx[3] = {1.0f + 1.0f * _Complex_I, 9.0f + 9.0f * _Complex_I, 2.0f + 2.0f * _Complex_I};
        float _Complex cy[3] = {3.0f + 3.0f * _Complex_I, 8.0f + 8.0f * _Complex_I, 4.0f + 4.0f * _Complex_I};

        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cx[0] - (3.0f + 3.0f * _Complex_I)) < 1e-6f,
                    "cswap negative stride swaps first reversed x element");
        ASSERT_TRUE(cabsf(cx[2] - (4.0f + 4.0f * _Complex_I)) < 1e-6f,
                    "cswap negative stride swaps second reversed x element");
        ASSERT_TRUE(cabsf(cy[0] - (1.0f + 1.0f * _Complex_I)) < 1e-6f,
                    "cswap negative stride swaps first reversed y element");
        ASSERT_TRUE(cabsf(cy[2] - (2.0f + 2.0f * _Complex_I)) < 1e-6f,
                    "cswap negative stride swaps second reversed y element");
    }

    {
        TEST_CASE("offset subset swap uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        float _Complex cx[7] = {50.0f + 0.0f * _Complex_I, 1.0f + 1.0f * _Complex_I,  40.0f + 0.0f * _Complex_I,
                                2.0f + 2.0f * _Complex_I,  30.0f + 0.0f * _Complex_I, 3.0f + 3.0f * _Complex_I,
                                20.0f + 0.0f * _Complex_I};
        float _Complex cy[7] = {60.0f + 0.0f * _Complex_I, 4.0f + 4.0f * _Complex_I,  70.0f + 0.0f * _Complex_I,
                                5.0f + 5.0f * _Complex_I,  80.0f + 0.0f * _Complex_I, 6.0f + 6.0f * _Complex_I,
                                90.0f + 0.0f * _Complex_I};

        cswap_(&n, &cx[1], &incx, &cy[1], &incy);
        ASSERT_TRUE(cabsf(cx[1] - (4.0f + 4.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[3] - (5.0f + 5.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cx[5] - (6.0f + 6.0f * _Complex_I)) < 1e-6f,
                    "cswap offset subset swaps only embedded x window");
        ASSERT_TRUE(cabsf(cy[1] - (1.0f + 1.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cy[3] - (2.0f + 2.0f * _Complex_I)) < 1e-6f &&
                        cabsf(cy[5] - (3.0f + 3.0f * _Complex_I)) < 1e-6f,
                    "cswap offset subset swaps only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_cswap_basic();
    print_test_summary("cswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
