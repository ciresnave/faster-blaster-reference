/* Individual test for sbatch_ */
#include "../test_common.h"
#include <stdio.h>

extern void sbatch_(const int *n, const float *alpha, const float *x, const int *incx, float *y, const int *incy,
                    const int *batch_count);

static void test_sbatch_basic(void) {
    TEST_CASE("sbatch: batch_count=2, n=2, alpha=1.0");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 2;
        float alpha = 1.0f;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[4] = {6.0f, 8.0f, 10.0f, 12.0f};
        sbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "sbatch batch_count=2 result mismatch");
    }

    TEST_CASE("sbatch: batch_count=1, n=3, alpha=2.0");
    {
        int n = 3, incx = 1, incy = 1, batch_count = 1;
        float alpha = 2.0f;
        float x[3] = {1.0f, 2.0f, 3.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        float expected[3] = {2.0f, 4.0f, 6.0f};
        sbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1e-6f), "sbatch batch_count=1 result mismatch");
    }

    TEST_CASE("sbatch: batch_count=2, n=2, alpha=0.0");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 2;
        float alpha = 0.0f;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        sbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "sbatch alpha=0 should not change y");
    }

    TEST_CASE("sbatch: non-unit increments preserve batch layout");
    {
        int n = 2, incx = 2, incy = 2, batch_count = 2;
        float alpha = 1.5f;
        float x[8] = {1.0f, 99.0f, 2.0f, 98.0f, 3.0f, 97.0f, 4.0f, 96.0f};
        float y[8] = {10.0f, 88.0f, 20.0f, 87.0f, 30.0f, 86.0f, 40.0f, 85.0f};
        float expected[8] = {11.5f, 88.0f, 23.0f, 87.0f, 34.5f, 86.0f, 46.0f, 85.0f};

        sbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_float_array(y, expected, 8, 1e-6f), "sbatch non-unit increments mismatch");
    }

    TEST_CASE("sbatch: zero batch leaves y unchanged");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 0;
        float alpha = 1.0f;
        float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        float expected[4] = {5.0f, 6.0f, 7.0f, 8.0f};

        sbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1e-6f), "sbatch zero batch should not change y");
    }
}

int main(void) {
    test_sbatch_basic();
    print_test_summary("sbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
