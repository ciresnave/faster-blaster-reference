/* Test for sgrowf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void sgrowf_(int *n, float *x, int *incx, float *y, int *incy, float *growth);

static void test_sgrowf_basic(void) {
    TEST_SUITE("sgrowf_ basic");

    TEST_CASE("computes max-norm growth with non-unit strides");
    {
        int n = 3;
        int incx = 2;
        int incy = 2;
        float x[6] = {-2.0F, 77.0F, 3.0F, 66.0F, 1.0F, 55.0F};
        float y[6] = {4.0F, 44.0F, -12.0F, 33.0F, 6.0F, 22.0F};
        const float expected_x[6] = {-2.0F, 77.0F, 3.0F, 66.0F, 1.0F, 55.0F};
        const float expected_y[6] = {4.0F, 44.0F, -12.0F, 33.0F, 6.0F, 22.0F};
        float growth = 0.0F;

        sgrowf_(&n, x, &incx, y, &incy, &growth);

        ASSERT_EQ_FLT(growth, 4.0F, 1.0e-6F, "strided growth ratio");
        ASSERT_TRUE(compare_float_array(x, expected_x, 6, 0.0F), "positive-stride x unchanged");
        ASSERT_TRUE(compare_float_array(y, expected_y, 6, 0.0F), "positive-stride y unchanged");
    }

    TEST_CASE("negative increments use offset windows and preserve guards");
    {
        int n = 3;
        int incx = -1;
        int incy = -2;
        float x_buf[5] = {777.0F, 2.0F, -4.0F, 1.0F, 666.0F};
        float y_buf[7] = {555.0F, -6.0F, 444.0F, 10.0F, 333.0F, 16.0F, 222.0F};
        const float expected_x[5] = {777.0F, 2.0F, -4.0F, 1.0F, 666.0F};
        const float expected_y[7] = {555.0F, -6.0F, 444.0F, 10.0F, 333.0F, 16.0F, 222.0F};
        float growth = -1.0F;

        sgrowf_(&n, x_buf + 1, &incx, y_buf + 1, &incy, &growth);

        ASSERT_EQ_FLT(growth, 4.0F, 1.0e-6F, "negative-stride growth ratio");
        ASSERT_TRUE(compare_float_array(x_buf, expected_x, 5, 0.0F), "negative-stride x unchanged");
        ASSERT_TRUE(compare_float_array(y_buf, expected_y, 7, 0.0F), "negative-stride y unchanged");
    }

    TEST_CASE("non-positive n returns one without touching inputs");
    {
        int n = 0;
        int incx = -3;
        int incy = 5;
        float growth = 0.0F;

        sgrowf_(&n, NULL, &incx, NULL, &incy, &growth);

        ASSERT_EQ_FLT(growth, 1.0F, 0.0F, "zero n quick return");

        n = -2;
        growth = 0.0F;
        sgrowf_(&n, NULL, &incx, NULL, &incy, &growth);

        ASSERT_EQ_FLT(growth, 1.0F, 0.0F, "negative n quick return");
    }

    TEST_CASE("zero input max returns one");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        float x[3] = {0.0F, -0.0F, 0.0F};
        float y[3] = {4.0F, -12.0F, 6.0F};
        const float expected_x[3] = {0.0F, -0.0F, 0.0F};
        const float expected_y[3] = {4.0F, -12.0F, 6.0F};
        float growth = 0.0F;

        sgrowf_(&n, x, &incx, y, &incy, &growth);

        ASSERT_EQ_FLT(growth, 1.0F, 0.0F, "zero input max");
        ASSERT_TRUE(compare_float_array_ieee(x, expected_x, 3, 0.0F), "zero-input x unchanged");
        ASSERT_TRUE(compare_float_array_ieee(y, expected_y, 3, 0.0F), "zero-input y unchanged");
    }
}

int main(void) {
    srand(42);
    test_sgrowf_basic();
    print_test_summary("sgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
