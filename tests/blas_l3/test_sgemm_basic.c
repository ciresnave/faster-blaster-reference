/*
 * test_sgemm_basic.c - Basic SGEMM tests (single-precision GEMM)
 */

#include "../test_common.h"
#include <stdio.h>


extern void sgemm_(char *transa, char *transb, int *m, int *n, int *k, float *alpha, float *a, int *lda, float *b,
                   int *ldb, float *beta, float *c, int *ldc);

static void test_sgemm_simple(void) {
    TEST_SUITE("SGEMM Basic Tests");

    TEST_CASE("SGEMM: small 2x2 multiply");
    {
        int m = 2, n = 2, k = 2;
        int lda = 2, ldb = 2, ldc = 2;
        char ta = 'N', tb = 'N';
        float alpha = 1.0f, beta = 0.0f;

        float a[] = {1.0f, 3.0f, 2.0f, 4.0f}; /* 2x2 column-major */
        float b[] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4];
        float expected[] = {17.0f, 39.0f, 23.0f, 53.0f}; /* A*B in column-major */

        sgemm_(&ta, &tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_float_array(c, expected, 4, 1e-6f), "SGEMM result");
    }
}

int main(void) {
    srand(42);
    test_sgemm_simple();
    print_test_summary("SGEMM Basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

