/* Individual test for dcopy_ (double float copy) */
#include "../test_common.h"
#include <stdio.h>

extern void dcopy_(int *n, const double *dx, int *incx, double *dy, int *incy);

static void test_dcopy_basic(void) {
    TEST_SUITE("dcopy_ basic");

    {
        TEST_CASE("unit stride copy n=4");
        int n = 4, incx = 1, incy = 1;
        double dx[4] = {1.0, 2.0, 3.0, 4.0};
        double dy[4] = {0.0, 0.0, 0.0, 0.0};
        dcopy_(&n, dx, &incx, dy, &incy);
        double expected[4] = {1.0, 2.0, 3.0, 4.0};
        ASSERT_TRUE(compare_double_array(dy, expected, 4, 1e-12), "dy matches dx after copy");
    }

    {
        TEST_CASE("stride-2 copy n=3");
        int n = 3, incx = 2, incy = 1;
        double dx[6] = {1.0, 99.0, 2.0, 99.0, 3.0, 99.0};
        double dy[3] = {0.0, 0.0, 0.0};
        dcopy_(&n, dx, &incx, dy, &incy);
        double expected[3] = {1.0, 2.0, 3.0};
        ASSERT_TRUE(compare_double_array(dy, expected, 3, 1e-12), "stride-2 copy selects correct elements");
    }

    {
        TEST_CASE("IEEE sentinels copy exactly");
        int n = 4, incx = 1, incy = 1;
        double dx[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double dy[4] = {1.0, 2.0, 3.0, 4.0};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dcopy_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array_ieee(dy, expected, 4, 0.0), "dcopy IEEE copy");
    }

    {
        TEST_CASE("zero length quick return leaves destination unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double dx[1] = {9.0};
        double dy[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        dcopy_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array_ieee(dy, expected, 3, 0.0), "dcopy zero-length quick return");
    }

    {
        TEST_CASE("negative strides copy reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double dx[3] = {1.0, 99.0, 2.0};
        double dy[3] = {0.0, 77.0, 0.0};
        double expected[3] = {1.0, 77.0, 2.0};

        dcopy_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array(dy, expected, 3, 1e-12), "dcopy negative stride");
    }

    {
        TEST_CASE("offset window copies only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double dx[5] = {99.0, 1.0, 77.0, 2.0, 55.0};
        double dy[5] = {88.0, 0.0, 66.0, 0.0, 44.0};
        double expected[5] = {88.0, 1.0, 66.0, 2.0, 44.0};

        dcopy_(&n, &dx[1], &incx, &dy[1], &incy);
        ASSERT_TRUE(compare_double_array(dy, expected, 5, 1e-12), "dcopy offset window");
    }
}

int main(void) {
    srand(42);
    test_dcopy_basic();
    print_test_summary("dcopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
