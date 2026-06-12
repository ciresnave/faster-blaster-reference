#include "../test_common.h"

extern void cblas_saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);

static void test_cblas_saxpy_batch_basic(void) {
    TEST_SUITE("cblas_saxpy_batch basic");

    TEST_CASE("unit stride updates every batch");
    {
        float x[] = {1.0F, -2.0F, 3.0F, 4.0F, 0.5F, -1.0F};
        float y[] = {10.0F, 20.0F, 30.0F, -5.0F, 6.0F, 7.0F};
        float expected[] = {11.5F, 17.0F, 34.5F, 1.0F, 6.75F, 5.5F};

        cblas_saxpy_batch(3, 1.5F, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 6, 1.0E-6F), "cblas_saxpy_batch unit stride");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        float x[] = {1.0F, 99.0F, -2.0F, 88.0F, 4.0F, 77.0F, -3.0F, 66.0F};
        float y[] = {5.0F, 11.0F, -1.0F, 22.0F, 2.0F, 33.0F, 6.0F, 44.0F};
        float expected[] = {4.5F, 11.0F, 0.0F, 22.0F, 0.0F, 33.0F, 7.5F, 44.0F};

        cblas_saxpy_batch(2, -0.5F, x, 2, y, 2, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 8, 1.0E-6F), "cblas_saxpy_batch subset stride");
    }

    TEST_CASE("special IEEE values propagate through the batch kernel");
    {
        float x[] = {(float)NAN, (float)INFINITY, (float)-INFINITY, FLT_TRUE_MIN};
        float y[] = {1.0F, -2.0F, 3.0F, -0.0F};
        float expected[] = {(float)NAN, (float)INFINITY, (float)-INFINITY, FLT_TRUE_MIN};

        cblas_saxpy_batch(4, 1.0F, x, 1, y, 1, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 0.0F), "cblas_saxpy_batch IEEE propagation");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float x[] = {9.0F, 8.0F, 7.0F};
        float y[] = {NAN, -0.0F, INFINITY};
        float expected[] = {NAN, -0.0F, INFINITY};

        cblas_saxpy_batch(0, 2.0F, x, 1, y, 1, 3);
        cblas_saxpy_batch(3, 2.0F, x, 1, y, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "cblas_saxpy_batch quick return");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        float x[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float y[] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F, 60.0F};
        float expected[] = {12.0F, 24.0F, 36.0F, 48.0F, 60.0F, 72.0F};

        cblas_saxpy_batch(3, 2.0F, x, -1, y, -1, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 6, 1.0E-6F), "cblas_saxpy_batch negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_saxpy_batch_basic();
    print_test_summary("cblas_saxpy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
