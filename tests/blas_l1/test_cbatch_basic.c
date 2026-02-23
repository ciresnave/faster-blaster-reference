/* Individual test for cbatch_ */
#include "../test_common.h"
#include <stdio.h>

extern void cbatch_(const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx,
                    float _Complex *y, const int *incy, const int *batch_count);

static void test_cbatch_basic(void) {
    TEST_CASE("cbatch: batch_count=1, n=1, alpha=1+0i");
    {
        int n = 1, incx = 1, incy = 1, batch_count = 1;
        float _Complex alpha = 1.0f + 0.0f * _Complex_I;
        float _Complex x[1] = {1.0f + 1.0f * _Complex_I};
        float _Complex y[1] = {2.0f + 2.0f * _Complex_I};
        float _Complex expected = 3.0f + 3.0f * _Complex_I;
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - expected) < 1e-5f, "cbatch batch_count=1 result mismatch");
    }

    TEST_CASE("cbatch: batch_count=2, n=1, alpha=1+0i");
    {
        int n = 1, incx = 1, incy = 1, batch_count = 2;
        float _Complex alpha = 1.0f + 0.0f * _Complex_I;
        float _Complex x[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float _Complex y[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex exp0 = 1.0f + 0.0f * _Complex_I;
        float _Complex exp1 = 0.0f + 1.0f * _Complex_I;
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - exp0) < 1e-5f, "cbatch batch 0 mismatch");
        ASSERT_TRUE(cabsf(y[1] - exp1) < 1e-5f, "cbatch batch 1 mismatch");
    }

    TEST_CASE("cbatch: batch_count=1, n=1, alpha=0+0i");
    {
        int n = 1, incx = 1, incy = 1, batch_count = 1;
        float _Complex alpha = 0.0f + 0.0f * _Complex_I;
        float _Complex x[1] = {5.0f + 5.0f * _Complex_I};
        float _Complex y[1] = {3.0f + 3.0f * _Complex_I};
        float _Complex expected = 3.0f + 3.0f * _Complex_I;
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - expected) < 1e-5f, "cbatch alpha=0 should not change y");
    }
}

int main(void) {
    test_cbatch_basic();
    print_test_summary("cbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
