/*
 * test_sgemv_basic.c - Basic SGEMV tests (single-precision GEMV)
 */

#include "../test_common.h"
#include <stdio.h>

extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta,
                   float *y, int *incy);

static void test_sgemv_simple(void) {
    TEST_SUITE("SGEMV Basic Tests");

    TEST_CASE("SGEMV: no transpose, small matrix");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        float alpha = 1.0f, beta = 0.0f;

        float a[] = {1.0f, 4.0f, 2.0f, 5.0f, 3.0f, 6.0f};
        float x[] = {1.0f, 1.0f, 1.0f};
        float y[2];
        float expected[] = {6.0f, 15.0f};

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, m, 1e-6f), "SGEMV result");
    }

    TEST_CASE("SGEMV: transpose, small matrix");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'T';
        float alpha = 1.0f, beta = 0.0f;

        float a[] = {1.0f, 4.0f, 2.0f, 5.0f, 3.0f, 6.0f}; /* 2x3 */
        /* For transposed op, x length = m (2), y length = n (3) */
        float x[] = {1.0f, 1.0f};
        float y[3];
        float expected[] = {5.0f, 7.0f, 9.0f}; /* A^T * x */

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, n, 1e-6f), "SGEMV transpose result");
    }

    TEST_CASE("SGEMV: beta non-zero");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        float alpha = 1.0f, beta = 1.0f;

        float a[] = {1.0f, 4.0f, 2.0f, 5.0f, 3.0f, 6.0f};
        float x[] = {1.0f, 1.0f, 1.0f};
        float y[] = {1.0f, 1.0f};
        float expected[] = {7.0f, 16.0f}; /* A*x + y */

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, m, 1e-6f), "SGEMV beta non-zero result");
    }
}

int main(void) {
    srand(42);
    test_sgemv_simple();
    print_test_summary("SGEMV Basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

