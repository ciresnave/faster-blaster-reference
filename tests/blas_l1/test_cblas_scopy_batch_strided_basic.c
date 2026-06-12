#include "../test_common.h"

extern void cblas_scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                      long long stride_y, int batch_count);

static void test_cblas_scopy_batch_strided_basic(void) {
    TEST_SUITE("cblas_scopy_batch_strided basic");

    TEST_CASE("unit stride copies every strided batch");
    {
        float x[] = {1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 88.0F};
        float y[] = {10.0F, 20.0F, 77.0F, 30.0F, 40.0F, 66.0F};
        float expected[] = {1.0F, 2.0F, 77.0F, 3.0F, 4.0F, 66.0F};

        cblas_scopy_batch_strided(2, x, 1, 3, y, 1, 3, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 6, 1.0E-6F), "cblas_scopy_batch_strided unit stride");
    }

    TEST_CASE("embedded subset windows respect per-batch strides");
    {
        float x[] = {1.0F, 99.0F, 2.0F, 98.0F, 97.0F, 3.0F, 96.0F, 4.0F, 95.0F, 94.0F};
        float y[] = {-1.0F, 77.0F, -2.0F, 78.0F, 79.0F, -3.0F, 66.0F, -4.0F, 67.0F, 68.0F};
        float expected[] = {1.0F, 77.0F, 2.0F, 78.0F, 79.0F, 3.0F, 66.0F, 4.0F, 67.0F, 68.0F};

        cblas_scopy_batch_strided(2, x, 2, 5, y, 2, 5, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 10, 1.0E-6F), "cblas_scopy_batch_strided subset stride");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        float x[] = {(float)NAN, -0.0F, (float)INFINITY, FLT_TRUE_MIN, 9.0F};
        float y[] = {1.0F, 2.0F, 3.0F, 4.0F, 7.0F};
        float expected[] = {(float)NAN, -0.0F, (float)INFINITY, FLT_TRUE_MIN, 7.0F};

        cblas_scopy_batch_strided(4, x, 1, 5, y, 1, 5, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 5, 0.0F), "cblas_scopy_batch_strided IEEE copy");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float x[] = {9.0F, 8.0F, 7.0F};
        float y[] = {(float)NAN, -0.0F, (float)INFINITY};
        float expected[] = {(float)NAN, -0.0F, (float)INFINITY};

        cblas_scopy_batch_strided(0, x, 1, 3, y, 1, 3, 3);
        cblas_scopy_batch_strided(3, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "cblas_scopy_batch_strided quick return");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        float x[] = {1.0F, 2.0F, 3.0F, 99.0F, 4.0F, 5.0F, 6.0F, 88.0F};
        float y[] = {10.0F, 20.0F, 30.0F, 77.0F, 40.0F, 50.0F, 60.0F, 66.0F};
        float expected[] = {1.0F, 2.0F, 3.0F, 77.0F, 4.0F, 5.0F, 6.0F, 66.0F};

        cblas_scopy_batch_strided(3, x, -1, 4, y, -1, 4, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 8, 1.0E-6F), "cblas_scopy_batch_strided negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_scopy_batch_strided_basic();
    print_test_summary("cblas_scopy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
