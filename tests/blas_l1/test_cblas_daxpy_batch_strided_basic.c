#include "../test_common.h"

extern void cblas_daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y,
                                      int incy, long long stride_y, int batch_count);

static void test_cblas_daxpy_batch_strided_basic(void) {
    TEST_SUITE("cblas_daxpy_batch_strided basic");

    TEST_CASE("unit stride updates every strided batch");
    {
        double x[] = {1.0, -2.0, 99.0, 4.0, 0.5, 88.0};
        double y[] = {10.0, 20.0, 77.0, -5.0, 6.0, 66.0};
        double expected[] = {11.5, 17.0, 77.0, 1.0, 6.75, 66.0};

        cblas_daxpy_batch_strided(2, 1.5, x, 1, 3, y, 1, 3, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 6, 1.0E-12), "cblas_daxpy_batch_strided unit stride");
    }

    TEST_CASE("embedded subset updates respect per-batch stride windows");
    {
        double x[] = {1.0, 99.0, -2.0, 88.0, 77.0, 4.0, 66.0, -3.0, 55.0, 44.0};
        double y[] = {5.0, 11.0, -1.0, 22.0, 33.0, 2.0, 44.0, 6.0, 55.0, 66.0};
        double expected[] = {4.5, 11.0, 0.0, 22.0, 33.0, 0.0, 44.0, 7.5, 55.0, 66.0};

        cblas_daxpy_batch_strided(2, -0.5, x, 2, 5, y, 2, 5, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 10, 1.0E-12), "cblas_daxpy_batch_strided subset stride");
    }

    TEST_CASE("special IEEE values propagate through the strided kernel");
    {
        double x[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN, 9.0};
        double y[] = {1.0, -2.0, 3.0, -0.0, 7.0};
        double expected[] = {NAN, INFINITY, -INFINITY, DBL_TRUE_MIN, 7.0};

        cblas_daxpy_batch_strided(4, 1.0, x, 1, 5, y, 1, 5, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 5, 0.0), "cblas_daxpy_batch_strided IEEE propagation");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double x[] = {9.0, 8.0, 7.0};
        double y[] = {NAN, -0.0, INFINITY};
        double expected[] = {NAN, -0.0, INFINITY};

        cblas_daxpy_batch_strided(0, 2.0, x, 1, 3, y, 1, 3, 3);
        cblas_daxpy_batch_strided(3, 2.0, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "cblas_daxpy_batch_strided quick return");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        double x[] = {1.0, 2.0, 3.0, 99.0, 4.0, 5.0, 6.0, 88.0};
        double y[] = {10.0, 20.0, 30.0, 77.0, 40.0, 50.0, 60.0, 66.0};
        double expected[] = {12.0, 24.0, 36.0, 77.0, 48.0, 60.0, 72.0, 66.0};

        cblas_daxpy_batch_strided(3, 2.0, x, -1, 4, y, -1, 4, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 8, 1.0E-12), "cblas_daxpy_batch_strided negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_daxpy_batch_strided_basic();
    print_test_summary("cblas_daxpy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
