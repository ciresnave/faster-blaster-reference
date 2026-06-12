#include "../test_common.h"

extern void cblas_dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);

static void test_cblas_dcopy_batch_basic(void) {
    TEST_SUITE("cblas_dcopy_batch basic");

    TEST_CASE("unit stride copies every batch");
    {
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {10.0, 20.0, 30.0, 40.0};
        double expected[] = {1.0, 2.0, 3.0, 4.0};

        cblas_dcopy_batch(2, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1.0E-12), "cblas_dcopy_batch unit stride");
    }

    TEST_CASE("embedded subset windows respect batch layout");
    {
        double x[] = {1.0, 99.0, 2.0, 98.0, 3.0, 97.0, 4.0, 96.0};
        double y[] = {-1.0, 77.0, -2.0, 77.0, -3.0, 66.0, -4.0, 66.0};
        double expected[] = {1.0, 77.0, 2.0, 77.0, 3.0, 66.0, 4.0, 66.0};

        cblas_dcopy_batch(2, x, 2, y, 2, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 8, 1.0E-12), "cblas_dcopy_batch subset windows");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        double x[] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double y[] = {1.0, 2.0, 3.0, 4.0};
        double expected[] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        cblas_dcopy_batch(2, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 0.0), "cblas_dcopy_batch IEEE copy");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double x[] = {9.0, 8.0, 7.0};
        double y[] = {NAN, -0.0, INFINITY};
        double expected[] = {NAN, -0.0, INFINITY};

        cblas_dcopy_batch(0, x, 1, y, 1, 3);
        cblas_dcopy_batch(3, x, 1, y, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "cblas_dcopy_batch quick return");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        double x[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double y[] = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
        double expected[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        cblas_dcopy_batch(3, x, -1, y, -1, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 6, 1.0E-12), "cblas_dcopy_batch negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_dcopy_batch_basic();
    print_test_summary("cblas_dcopy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
