/* Test for scher2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void scher2_(char *uplo, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);

static void test_scher2_basic(void) {
    TEST_SUITE("scher2_ basic");

    TEST_CASE("n<=0 leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        float alpha = 2.0F;
        float x[1] = {3.0F};
        int incx = 1;
        float y[1] = {4.0F};
        int incy = 1;
        float a[1] = {7.0F};
        int lda = 1;

        scher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_EQ_FLT(7.0F, a[0], 0.0F, "scher2_ n<=0 preserves a");
    }

    TEST_CASE("alpha=0 leaves matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        float alpha = 0.0F;
        float x[2] = {1.0F, 2.0F};
        int incx = 1;
        float y[2] = {3.0F, 4.0F};
        int incy = 1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int lda = 2;

        scher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_EQ_FLT(1.0F, a[0], 0.0F, "scher2_ alpha=0 a[0]");
        ASSERT_EQ_FLT(2.0F, a[1], 0.0F, "scher2_ alpha=0 a[1]");
        ASSERT_EQ_FLT(3.0F, a[2], 0.0F, "scher2_ alpha=0 a[2]");
        ASSERT_EQ_FLT(4.0F, a[3], 0.0F, "scher2_ alpha=0 a[3]");
    }

    TEST_CASE("upper update touches only upper triangle");
    {
        char uplo = 'u';
        int n = 3;
        float alpha = 2.0F;
        float x[3] = {1.0F, 2.0F, 3.0F};
        int incx = 1;
        float y[3] = {4.0F, 5.0F, 6.0F};
        int incy = 1;
        float a[9] = {10.0F, 11.0F, 12.0F, 20.0F, 21.0F, 22.0F, 30.0F, 31.0F, 32.0F};
        int lda = 3;

        scher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);

        ASSERT_EQ_FLT(26.0F, a[0], 0.0F, "scher2_ upper a(0,0)");
        ASSERT_EQ_FLT(11.0F, a[1], 0.0F, "scher2_ upper preserves a(1,0)");
        ASSERT_EQ_FLT(12.0F, a[2], 0.0F, "scher2_ upper preserves a(2,0)");
        ASSERT_EQ_FLT(46.0F, a[3], 0.0F, "scher2_ upper a(0,1)");
        ASSERT_EQ_FLT(61.0F, a[4], 0.0F, "scher2_ upper a(1,1)");
        ASSERT_EQ_FLT(22.0F, a[5], 0.0F, "scher2_ upper preserves a(2,1)");
        ASSERT_EQ_FLT(66.0F, a[6], 0.0F, "scher2_ upper a(0,2)");
        ASSERT_EQ_FLT(85.0F, a[7], 0.0F, "scher2_ upper a(1,2)");
        ASSERT_EQ_FLT(104.0F, a[8], 0.0F, "scher2_ upper a(2,2)");
    }

    TEST_CASE("lower update respects strides and touches only lower triangle");
    {
        char uplo = 'L';
        int n = 3;
        float alpha = 0.5F;
        float x[5] = {1.0F, 99.0F, 2.0F, 99.0F, 3.0F};
        int incx = 2;
        float y[5] = {4.0F, 88.0F, 5.0F, 88.0F, 6.0F};
        int incy = 2;
        float a[9] = {10.0F, 11.0F, 12.0F, 20.0F, 21.0F, 22.0F, 30.0F, 31.0F, 32.0F};
        int lda = 3;

        scher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);

        ASSERT_EQ_FLT(14.0F, a[0], 0.0F, "scher2_ lower a(0,0)");
        ASSERT_EQ_FLT(17.5F, a[1], 0.0F, "scher2_ lower a(1,0)");
        ASSERT_EQ_FLT(21.0F, a[2], 0.0F, "scher2_ lower a(2,0)");
        ASSERT_EQ_FLT(20.0F, a[3], 0.0F, "scher2_ lower preserves a(0,1)");
        ASSERT_EQ_FLT(31.0F, a[4], 0.0F, "scher2_ lower a(1,1)");
        ASSERT_EQ_FLT(35.5F, a[5], 0.0F, "scher2_ lower a(2,1)");
        ASSERT_EQ_FLT(30.0F, a[6], 0.0F, "scher2_ lower preserves a(0,2)");
        ASSERT_EQ_FLT(31.0F, a[7], 0.0F, "scher2_ lower preserves a(1,2)");
        ASSERT_EQ_FLT(50.0F, a[8], 0.0F, "scher2_ lower a(2,2)");
    }
}

int main(void) {
    srand(42);
    test_scher2_basic();
    print_test_summary("scher2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
