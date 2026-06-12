/* Individual test for zswap_ (double complex swap) */
#include "../test_common.h"
#include <stdio.h>

extern void zswap_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy);

static void test_zswap_basic(void) {
    TEST_SUITE("zswap_ basic");

    {
        TEST_CASE("swap 2 double complex elements");
        int n = 2, incx = 1, incy = 1;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex zy[2] = {5.0 + 6.0 * _Complex_I, 7.0 + 8.0 * _Complex_I};
        double _Complex orig_zx0 = zx[0], orig_zx1 = zx[1];
        double _Complex orig_zy0 = zy[0], orig_zy1 = zy[1];
        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zx[0] - orig_zy0) < 1e-12, "zx[0] now holds original zy[0]");
        ASSERT_TRUE(cabs(zx[1] - orig_zy1) < 1e-12, "zx[1] now holds original zy[1]");
        ASSERT_TRUE(cabs(zy[0] - orig_zx0) < 1e-12, "zy[0] now holds original zx[0]");
        ASSERT_TRUE(cabs(zy[1] - orig_zx1) < 1e-12, "zy[1] now holds original zx[1]");
    }

    {
        TEST_CASE("swap single double complex element");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex zy[1] = {4.0 + 5.0 * _Complex_I};
        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zx[0] - (4.0 + 5.0 * _Complex_I)) < 1e-12, "zx[0] == 4+5i");
        ASSERT_TRUE(cabs(zy[0] - (2.0 + 3.0 * _Complex_I)) < 1e-12, "zy[0] == 2+3i");
    }

    {
        TEST_CASE("IEEE sentinels swap exactly");
        int n = 2, incx = 1, incy = 1;
        double _Complex zx[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        double _Complex zy[2] = {-INFINITY + (0.0 * _Complex_I), DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex expx[2] = {-INFINITY + (0.0 * _Complex_I), DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex expy[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(compare_complex_double_array_ieee(zx, expx, 2, 0.0), "zswap IEEE x");
        ASSERT_TRUE(compare_complex_double_array_ieee(zy, expy, 2, 0.0), "zswap IEEE y");
    }

    {
        TEST_CASE("zero length quick return leaves vectors unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex zx[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        double _Complex zy[2] = {-INFINITY + (0.0 * _Complex_I), DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex expx[2] = {zx[0], zx[1]};
        double _Complex expy[2] = {zy[0], zy[1]};

        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(compare_complex_double_array_ieee(zx, expx, 2, 0.0), "zswap zero length leaves x unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(zy, expy, 2, 0.0), "zswap zero length leaves y unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double _Complex zx[3] = {1.0 + 1.0 * _Complex_I, 9.0 + 9.0 * _Complex_I, 2.0 + 2.0 * _Complex_I};
        double _Complex zy[3] = {3.0 + 3.0 * _Complex_I, 8.0 + 8.0 * _Complex_I, 4.0 + 4.0 * _Complex_I};

        zswap_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(cabs(zx[0] - (3.0 + 3.0 * _Complex_I)) < 1e-12,
                    "zswap negative stride swaps first reversed x element");
        ASSERT_TRUE(cabs(zx[2] - (4.0 + 4.0 * _Complex_I)) < 1e-12,
                    "zswap negative stride swaps second reversed x element");
        ASSERT_TRUE(cabs(zy[0] - (1.0 + 1.0 * _Complex_I)) < 1e-12,
                    "zswap negative stride swaps first reversed y element");
        ASSERT_TRUE(cabs(zy[2] - (2.0 + 2.0 * _Complex_I)) < 1e-12,
                    "zswap negative stride swaps second reversed y element");
    }

    {
        TEST_CASE("offset subset swap uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        double _Complex zx[7] = {50.0 + 0.0 * _Complex_I, 1.0 + 1.0 * _Complex_I,  40.0 + 0.0 * _Complex_I,
                                 2.0 + 2.0 * _Complex_I,  30.0 + 0.0 * _Complex_I, 3.0 + 3.0 * _Complex_I,
                                 20.0 + 0.0 * _Complex_I};
        double _Complex zy[7] = {60.0 + 0.0 * _Complex_I, 4.0 + 4.0 * _Complex_I,  70.0 + 0.0 * _Complex_I,
                                 5.0 + 5.0 * _Complex_I,  80.0 + 0.0 * _Complex_I, 6.0 + 6.0 * _Complex_I,
                                 90.0 + 0.0 * _Complex_I};

        zswap_(&n, &zx[1], &incx, &zy[1], &incy);
        ASSERT_TRUE(cabs(zx[1] - (4.0 + 4.0 * _Complex_I)) < 1e-12 && cabs(zx[3] - (5.0 + 5.0 * _Complex_I)) < 1e-12 &&
                        cabs(zx[5] - (6.0 + 6.0 * _Complex_I)) < 1e-12,
                    "zswap offset subset swaps only embedded x window");
        ASSERT_TRUE(cabs(zy[1] - (1.0 + 1.0 * _Complex_I)) < 1e-12 && cabs(zy[3] - (2.0 + 2.0 * _Complex_I)) < 1e-12 &&
                        cabs(zy[5] - (3.0 + 3.0 * _Complex_I)) < 1e-12,
                    "zswap offset subset swaps only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_zswap_basic();
    print_test_summary("zswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
