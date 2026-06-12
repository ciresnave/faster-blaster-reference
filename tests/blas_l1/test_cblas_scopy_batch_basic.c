#include "../test_common.h"

extern void cblas_scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);

static void test_cblas_scopy_batch_basic(void) {
    TEST_SUITE("cblas_scopy_batch basic");

    TEST_CASE("unit stride copies every batch");
    {
        float x[] = {1.0F, 2.0F, 3.0F, 4.0F};
        float y[] = {10.0F, 20.0F, 30.0F, 40.0F};
        float expected[] = {1.0F, 2.0F, 3.0F, 4.0F};

        cblas_scopy_batch(2, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1.0E-6F), "cblas_scopy_batch unit stride");
    }

    TEST_CASE("embedded subset windows respect batch layout");
    {
        float x[] = {1.0F, 99.0F, 2.0F, 98.0F, 3.0F, 97.0F, 4.0F, 96.0F};
        float y[] = {-1.0F, 77.0F, -2.0F, 77.0F, -3.0F, 66.0F, -4.0F, 66.0F};
        float expected[] = {1.0F, 77.0F, 2.0F, 77.0F, 3.0F, 66.0F, 4.0F, 66.0F};

        cblas_scopy_batch(2, x, 2, y, 2, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 8, 1.0E-6F), "cblas_scopy_batch subset windows");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        float x[] = {(float)NAN, -0.0F, (float)INFINITY, FLT_TRUE_MIN};
        float y[] = {1.0F, 2.0F, 3.0F, 4.0F};
        float expected[] = {(float)NAN, -0.0F, (float)INFINITY, FLT_TRUE_MIN};

        cblas_scopy_batch(2, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 0.0F), "cblas_scopy_batch IEEE copy");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float x[] = {9.0F, 8.0F, 7.0F};
        float y[] = {(float)NAN, -0.0F, (float)INFINITY};
        float expected[] = {(float)NAN, -0.0F, (float)INFINITY};

        cblas_scopy_batch(0, x, 1, y, 1, 3);
        cblas_scopy_batch(3, x, 1, y, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "cblas_scopy_batch quick return");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        float x[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float y[] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F, 60.0F};
        float expected[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};

        cblas_scopy_batch(3, x, -1, y, -1, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 6, 1.0E-6F), "cblas_scopy_batch negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_scopy_batch_basic();
    print_test_summary("cblas_scopy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
