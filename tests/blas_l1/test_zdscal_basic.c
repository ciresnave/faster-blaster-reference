/* Individual test for zdscal_ (double complex scale by real double scalar) */
#include "../test_common.h"
#include <stdio.h>

extern void zdscal_(int *n, const double *da, double _Complex *zx, int *incx);

static void test_zdscal_basic(void) {
    TEST_SUITE("zdscal_ basic");

    {
        TEST_CASE("scale [(1+2i),(3+4i)] by real 0.5");
        int n = 2, incx = 1;
        double da = 0.5;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (0.5 + 1.0 * _Complex_I)) < 1e-12, "zx[0] == 0.5+1i");
        ASSERT_TRUE(cabs(zx[1] - (1.5 + 2.0 * _Complex_I)) < 1e-12, "zx[1] == 1.5+2i");
    }

    {
        TEST_CASE("scale by real 1.0 (identity)");
        int n = 1, incx = 1;
        double da = 1.0;
        double _Complex zx[1] = {7.0 + 3.0 * _Complex_I};
        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (7.0 + 3.0 * _Complex_I)) < 1e-12, "zx[0] unchanged == 7+3i");
    }

    {
        TEST_CASE("IEEE sentinels scale predictably by one");
        int n = 3, incx = 1;
        double da = 1.0;
        double _Complex zx[3] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                 DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex expected[3] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                       DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};

        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(compare_complex_double_array_ieee(zx, expected, 3, 0.0), "zdscal IEEE scale by one");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        double da = -3.0;
        double _Complex zx[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        double _Complex expected[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(compare_complex_double_array_ieee(zx, expected, 2, 0.0),
                    "zdscal zero length leaves vector unchanged");
    }

    {
        TEST_CASE("honors non-unit positive stride");
        int n = 2;
        int incx = 2;
        double da = -2.0;
        double _Complex zx[3] = {1.0 + 1.0 * _Complex_I, 9.0 + 9.0 * _Complex_I, 2.0 - 1.0 * _Complex_I};

        zdscal_(&n, &da, zx, &incx);
        ASSERT_TRUE(cabs(zx[0] - (-2.0 - 2.0 * _Complex_I)) < 1e-12, "zdscal scales first strided element");
        ASSERT_TRUE(cabs(zx[1] - (9.0 + 9.0 * _Complex_I)) < 1e-12, "zdscal leaves guard element untouched");
        ASSERT_TRUE(cabs(zx[2] - (-4.0 + 2.0 * _Complex_I)) < 1e-12, "zdscal scales second strided element");
    }

    {
        TEST_CASE("offset subset scaling uses only embedded window");
        int n = 3;
        int incx = 2;
        double da = 0.5;
        double _Complex zx[7] = {50.0 + 0.0 * _Complex_I, 1.0 + 2.0 * _Complex_I,  40.0 + 0.0 * _Complex_I,
                                 3.0 + 4.0 * _Complex_I,  30.0 + 0.0 * _Complex_I, -2.0 + 6.0 * _Complex_I,
                                 20.0 + 0.0 * _Complex_I};

        zdscal_(&n, &da, &zx[1], &incx);
        ASSERT_TRUE(cabs(zx[1] - (0.5 + 1.0 * _Complex_I)) < 1e-12 && cabs(zx[3] - (1.5 + 2.0 * _Complex_I)) < 1e-12 &&
                        cabs(zx[5] - (-1.0 + 3.0 * _Complex_I)) < 1e-12,
                    "zdscal offset subset scales only embedded window");
        ASSERT_TRUE(
            cabs(zx[0] - (50.0 + 0.0 * _Complex_I)) < 1e-12 && cabs(zx[2] - (40.0 + 0.0 * _Complex_I)) < 1e-12 &&
                cabs(zx[4] - (30.0 + 0.0 * _Complex_I)) < 1e-12 && cabs(zx[6] - (20.0 + 0.0 * _Complex_I)) < 1e-12,
            "zdscal offset subset leaves guard cells untouched");
    }
}

int main(void) {
    srand(42);
    test_zdscal_basic();
    print_test_summary("zdscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
