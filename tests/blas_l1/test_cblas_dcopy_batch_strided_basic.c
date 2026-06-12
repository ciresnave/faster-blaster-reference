#include "../test_common.h"

extern void cblas_dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                      long long stride_y, int batch_count);

static void test_cblas_dcopy_batch_strided_basic(void) {
    TEST_SUITE("cblas_dcopy_batch_strided basic");

    TEST_CASE("unit stride copies every strided batch");
    {
        double x[] = {1.0, 2.0, 99.0, 3.0, 4.0, 88.0};
        double y[] = {10.0, 20.0, 77.0, 30.0, 40.0, 66.0};
        double expected[] = {1.0, 2.0, 77.0, 3.0, 4.0, 66.0};

        cblas_dcopy_batch_strided(2, x, 1, 3, y, 1, 3, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 6, 1.0E-12), "cblas_dcopy_batch_strided unit stride");
    }

    TEST_CASE("embedded subset windows respect per-batch strides");
    {
        double x[] = {1.0, 99.0, 2.0, 98.0, 97.0, 3.0, 96.0, 4.0, 95.0, 94.0};
        double y[] = {-1.0, 77.0, -2.0, 78.0, 79.0, -3.0, 66.0, -4.0, 67.0, 68.0};
        double expected[] = {1.0, 77.0, 2.0, 78.0, 79.0, 3.0, 66.0, 4.0, 67.0, 68.0};

        cblas_dcopy_batch_strided(2, x, 2, 5, y, 2, 5, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 10, 1.0E-12), "cblas_dcopy_batch_strided subset stride");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        double x[] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, 9.0};
        double y[] = {1.0, 2.0, 3.0, 4.0, 7.0};
        double expected[] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, 7.0};

        cblas_dcopy_batch_strided(4, x, 1, 5, y, 1, 5, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 5, 0.0), "cblas_dcopy_batch_strided IEEE copy");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double x[] = {9.0, 8.0, 7.0};
        double y[] = {NAN, -0.0, INFINITY};
        double expected[] = {NAN, -0.0, INFINITY};

        cblas_dcopy_batch_strided(0, x, 1, 3, y, 1, 3, 3);
        cblas_dcopy_batch_strided(3, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "cblas_dcopy_batch_strided quick return");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        double x[] = {1.0, 2.0, 3.0, 99.0, 4.0, 5.0, 6.0, 88.0};
        double y[] = {10.0, 20.0, 30.0, 77.0, 40.0, 50.0, 60.0, 66.0};
        double expected[] = {1.0, 2.0, 3.0, 77.0, 4.0, 5.0, 6.0, 66.0};

        cblas_dcopy_batch_strided(3, x, -1, 4, y, -1, 4, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 8, 1.0E-12), "cblas_dcopy_batch_strided negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_dcopy_batch_strided_basic();
    print_test_summary("cblas_dcopy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
