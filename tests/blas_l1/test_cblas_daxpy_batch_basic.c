#include "../test_common.h"

extern void cblas_daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);

static void test_cblas_daxpy_batch_basic(void) {
    TEST_SUITE("cblas_daxpy_batch basic");

    TEST_CASE("unit stride updates every batch");
    {
        double x[] = {1.0, -2.0, 3.0, 4.0, 0.5, -1.0};
        double y[] = {10.0, 20.0, 30.0, -5.0, 6.0, 7.0};
        double expected[] = {11.5, 17.0, 34.5, 1.0, 6.75, 5.5};

        cblas_daxpy_batch(3, 1.5, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 6, 1.0E-12), "cblas_daxpy_batch unit stride");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        double x[] = {1.0, 99.0, -2.0, 88.0, 4.0, 77.0, -3.0, 66.0};
        double y[] = {5.0, 11.0, -1.0, 22.0, 2.0, 33.0, 6.0, 44.0};
        double expected[] = {4.5, 11.0, 0.0, 22.0, 0.0, 33.0, 7.5, 44.0};

        cblas_daxpy_batch(2, -0.5, x, 2, y, 2, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 8, 1.0E-12), "cblas_daxpy_batch subset stride");
    }

    TEST_CASE("special IEEE values propagate through the batch kernel");
    {
        double x[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN};
        double y[] = {1.0, -2.0, 3.0, -0.0};
        double expected[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN};

        cblas_daxpy_batch(4, 1.0, x, 1, y, 1, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 0.0), "cblas_daxpy_batch IEEE propagation");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double x[] = {9.0, 8.0, 7.0};
        double y[] = {NAN, -0.0, INFINITY};
        double expected[] = {NAN, -0.0, INFINITY};

        cblas_daxpy_batch(0, 2.0, x, 1, y, 1, 3);
        cblas_daxpy_batch(3, 2.0, x, 1, y, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "cblas_daxpy_batch quick return");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        double x[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double y[] = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
        double expected[] = {12.0, 24.0, 36.0, 48.0, 60.0, 72.0};

        cblas_daxpy_batch(3, 2.0, x, -1, y, -1, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 6, 1.0E-12), "cblas_daxpy_batch negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_daxpy_batch_basic();
    print_test_summary("cblas_daxpy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
