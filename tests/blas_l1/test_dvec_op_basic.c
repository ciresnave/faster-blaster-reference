/* Individual test for dvec_op_ */
#include "../test_common.h"
#include <stdio.h>

extern void dvec_op_(const int *n, const double *x, const int *incx, const double *y, const int *incy, double *z,
                     const int *incz, double (*op)(double, double));

static double add_doubles(double a, double b) {
    return a + b;
}

static void test_dvec_op_basic(void) {
    TEST_CASE("dvec_op: n=3, z = x + y -> [5,7,9]");
    {
        int n = 3, incx = 1, incy = 1, incz = 1;
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {4.0, 5.0, 6.0};
        double z[3] = {0.0, 0.0, 0.0};
        double expected[3] = {5.0, 7.0, 9.0};
        dvec_op_(&n, x, &incx, y, &incy, z, &incz, add_doubles);
        ASSERT_TRUE(compare_double_array(z, expected, 3, 1e-10), "dvec_op add [5,7,9] mismatch");
    }

    TEST_CASE("dvec_op: n=1");
    {
        int n = 1, incx = 1, incy = 1, incz = 1;
        double x[1] = {3.0};
        double y[1] = {7.0};
        double z[1] = {0.0};
        dvec_op_(&n, x, &incx, y, &incy, z, &incz, add_doubles);
        ASSERT_EQ_DBL(z[0], 10.0, 1e-10, "dvec_op single element 3+7=10");
    }

    TEST_CASE("dvec_op: n=4, z = x + y");
    {
        int n = 4, incx = 1, incy = 1, incz = 1;
        double x[4] = {1.0, 0.0, -1.0, 2.0};
        double y[4] = {0.0, 1.0, 1.0, 3.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        double expected[4] = {1.0, 1.0, 0.0, 5.0};
        dvec_op_(&n, x, &incx, y, &incy, z, &incz, add_doubles);
        ASSERT_TRUE(compare_double_array(z, expected, 4, 1e-10), "dvec_op n=4 add mismatch");
    }
}

int main(void) {
    test_dvec_op_basic();
    print_test_summary("dvec_op_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
