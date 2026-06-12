#include "../test_common.h"

extern void daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
extern void cblas_daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);

static void test_daxpby_basic(void) {
    TEST_SUITE("daxpby basic");

    TEST_CASE("unit stride blend");
    {
        double x[] = {1.0, -2.0, 3.0, -4.0};
        double y[] = {5.0, 6.0, 7.0, 8.0};
        double expected[] = {4.0, 0.0, 8.0, -2.0};

        daxpby(4, 1.5, x, 1, 0.5, y, 1);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1.0E-12), "daxpby unit stride");
    }

    TEST_CASE("cblas alias updates only embedded subset");
    {
        double x[] = {99.0, 1.0, 77.0, -2.0, 55.0};
        double y[] = {88.0, 4.0, 66.0, -1.0, 44.0};
        double expected[] = {88.0, 0.5, 66.0, 0.75, 44.0};

        cblas_daxpby(2, -0.5, &x[1], 2, 0.25, &y[1], 2);
        ASSERT_TRUE(compare_double_array(y, expected, 5, 1.0E-12), "cblas_daxpby subset window");
    }

    TEST_CASE("beta-only scaling with alpha zero");
    {
        double x[] = {1.0, 2.0, 3.0};
        double y[] = {10.0, -20.0, 30.0};
        double expected[] = {-5.0, 10.0, -15.0};

        daxpby(3, 0.0, x, 1, -0.5, y, 1);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1.0E-12), "daxpby beta-only path");
    }

    TEST_CASE("special IEEE values propagate when beta is zero");
    {
        double x[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN};
        double y[] = {1.0, -2.0, 3.0, -0.0};
        double expected[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN};

        daxpby(4, 1.0, x, 1, 0.0, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 0.0), "daxpby IEEE propagation");
    }

    TEST_CASE("zero length quick return leaves y unchanged");
    {
        double x[] = {9.0};
        double y[] = {NAN, -0.0, INFINITY};
        double expected[] = {NAN, -0.0, INFINITY};

        cblas_daxpby(0, 1.5, x, 1, -2.0, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "cblas_daxpby quick return");
    }

    TEST_CASE("negative increments walk backward");
    {
        double x[] = {1.0, 2.0, 3.0};
        double y[] = {10.0, 20.0, 30.0};
        double expected[] = {12.0, 24.0, 36.0};

        daxpby(3, 2.0, x, -1, 1.0, y, -1);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1.0E-12), "daxpby negative increments");
    }
}

int main(void) {
    srand(42);
    test_daxpby_basic();
    print_test_summary("daxpby");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}