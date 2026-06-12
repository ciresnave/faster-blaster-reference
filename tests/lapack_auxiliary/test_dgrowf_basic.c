/* Test for dgrowf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dgrowf_(int *n, double *x, int *incx, double *y, int *incy, double *growth);

static void test_dgrowf_basic(void) {
    TEST_SUITE("dgrowf_ basic");

    TEST_CASE("computes max-norm growth with non-unit strides");
    {
        int n = 3;
        int incx = 2;
        int incy = 2;
        double x[6] = {-2.0, 77.0, 3.0, 66.0, 1.0, 55.0};
        double y[6] = {4.0, 44.0, -12.0, 33.0, 6.0, 22.0};
        const double expected_x[6] = {-2.0, 77.0, 3.0, 66.0, 1.0, 55.0};
        const double expected_y[6] = {4.0, 44.0, -12.0, 33.0, 6.0, 22.0};
        double growth = 0.0;

        dgrowf_(&n, x, &incx, y, &incy, &growth);

        ASSERT_EQ_DBL(growth, 4.0, 1.0e-12, "strided growth ratio");
        ASSERT_TRUE(compare_double_array(x, expected_x, 6, 0.0), "positive-stride x unchanged");
        ASSERT_TRUE(compare_double_array(y, expected_y, 6, 0.0), "positive-stride y unchanged");
    }

    TEST_CASE("negative increments use offset windows and preserve guards");
    {
        int n = 3;
        int incx = -1;
        int incy = -2;
        double x_buf[5] = {777.0, 2.0, -4.0, 1.0, 666.0};
        double y_buf[7] = {555.0, -6.0, 444.0, 10.0, 333.0, 16.0, 222.0};
        const double expected_x[5] = {777.0, 2.0, -4.0, 1.0, 666.0};
        const double expected_y[7] = {555.0, -6.0, 444.0, 10.0, 333.0, 16.0, 222.0};
        double growth = -1.0;

        dgrowf_(&n, x_buf + 1, &incx, y_buf + 1, &incy, &growth);

        ASSERT_EQ_DBL(growth, 4.0, 1.0e-12, "negative-stride growth ratio");
        ASSERT_TRUE(compare_double_array(x_buf, expected_x, 5, 0.0), "negative-stride x unchanged");
        ASSERT_TRUE(compare_double_array(y_buf, expected_y, 7, 0.0), "negative-stride y unchanged");
    }

    TEST_CASE("non-positive n returns one without touching inputs");
    {
        int n = 0;
        int incx = -3;
        int incy = 5;
        double growth = 0.0;

        dgrowf_(&n, NULL, &incx, NULL, &incy, &growth);

        ASSERT_EQ_DBL(growth, 1.0, 0.0, "zero n quick return");

        n = -2;
        growth = 0.0;
        dgrowf_(&n, NULL, &incx, NULL, &incy, &growth);

        ASSERT_EQ_DBL(growth, 1.0, 0.0, "negative n quick return");
    }

    TEST_CASE("zero input max returns one");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        double x[3] = {0.0, -0.0, 0.0};
        double y[3] = {4.0, -12.0, 6.0};
        const double expected_x[3] = {0.0, -0.0, 0.0};
        const double expected_y[3] = {4.0, -12.0, 6.0};
        double growth = 0.0;

        dgrowf_(&n, x, &incx, y, &incy, &growth);

        ASSERT_EQ_DBL(growth, 1.0, 0.0, "zero input max");
        ASSERT_TRUE(compare_double_array_ieee(x, expected_x, 3, 0.0), "zero-input x unchanged");
        ASSERT_TRUE(compare_double_array_ieee(y, expected_y, 3, 0.0), "zero-input y unchanged");
    }
}

int main(void) {
    srand(42);
    test_dgrowf_basic();
    print_test_summary("dgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
