/* Individual test for cbatch_ */
#include "../test_common.h"
#include <stdio.h>

static float _Complex fc(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

extern void cbatch_(const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx,
                    float _Complex *y, const int *incy, const int *batch_count);

static void test_cbatch_basic(void) {
    TEST_CASE("cbatch: batch_count=1, n=1, alpha=1+0i");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 1;
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[1] = {fc(1.0F, 1.0F)};
        float _Complex y[1] = {fc(2.0F, 2.0F)};
        float _Complex expected = fc(3.0F, 3.0F);
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - expected) < 1e-5F, "cbatch batch_count=1 result mismatch");
    }

    TEST_CASE("cbatch: batch_count=2, n=1, alpha=1+0i");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[2] = {fc(1.0F, 0.0F), fc(0.0F, 1.0F)};
        float _Complex y[2] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        float _Complex exp0 = fc(1.0F, 0.0F);
        float _Complex exp1 = fc(0.0F, 1.0F);
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - exp0) < 1e-5F, "cbatch batch 0 mismatch");
        ASSERT_TRUE(cabsf(y[1] - exp1) < 1e-5F, "cbatch batch 1 mismatch");
    }

    TEST_CASE("cbatch: batch_count=1, n=1, alpha=0+0i");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 1;
        float _Complex alpha = fc(0.0F, 0.0F);
        float _Complex x[1] = {fc(5.0F, 5.0F)};
        float _Complex y[1] = {fc(3.0F, 3.0F)};
        float _Complex expected = fc(3.0F, 3.0F);
        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - expected) < 1e-5F, "cbatch alpha=0 should not change y");
    }

    TEST_CASE("cbatch: non-unit increments preserve batch layout");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int batch_count = 2;
        float _Complex alpha = fc(1.0F, 0.5F);
        float _Complex x[8] = {fc(1.0F, 0.0F),  fc(99.0F, 0.0F), fc(2.0F, 1.0F), fc(98.0F, 0.0F),
                               fc(3.0F, -1.0F), fc(97.0F, 0.0F), fc(4.0F, 0.0F), fc(96.0F, 0.0F)};
        float _Complex y[8] = {fc(10.0F, 0.0F), fc(88.0F, 0.0F), fc(20.0F, 0.0F), fc(87.0F, 0.0F),
                               fc(30.0F, 0.0F), fc(86.0F, 0.0F), fc(40.0F, 0.0F), fc(85.0F, 0.0F)};

        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - fc(11.0F, 0.5F)) < 1e-5F, "cbatch strided batch0 y[0]");
        ASSERT_TRUE(cabsf(y[2] - fc(21.5F, 2.0F)) < 1e-5F, "cbatch strided batch0 y[1]");
        ASSERT_TRUE(cabsf(y[4] - fc(33.5F, 0.5F)) < 1e-5F, "cbatch strided batch1 y[0]");
        ASSERT_TRUE(cabsf(y[6] - fc(44.0F, 2.0F)) < 1e-5F, "cbatch strided batch1 y[1]");
        ASSERT_TRUE(cabsf(y[1] - fc(88.0F, 0.0F)) < 1e-5F, "cbatch guard y[1]");
        ASSERT_TRUE(cabsf(y[3] - fc(87.0F, 0.0F)) < 1e-5F, "cbatch guard y[3]");
        ASSERT_TRUE(cabsf(y[5] - fc(86.0F, 0.0F)) < 1e-5F, "cbatch guard y[5]");
        ASSERT_TRUE(cabsf(y[7] - fc(85.0F, 0.0F)) < 1e-5F, "cbatch guard y[7]");
    }

    TEST_CASE("cbatch: zero batch leaves y unchanged");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 0;
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[1] = {fc(5.0F, 5.0F)};
        float _Complex y[1] = {fc(3.0F, 3.0F)};
        float _Complex expected = fc(3.0F, 3.0F);

        cbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabsf(y[0] - expected) < 1e-5F, "cbatch zero batch should not change y");
    }
}

int main(void) {
    test_cbatch_basic();
    print_test_summary("cbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
