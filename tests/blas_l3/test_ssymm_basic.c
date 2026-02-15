
/* Auto-generated test for ssymm */
#include "../test_common.h"
#include <stdio.h>

extern void sgemm_(char *transa, char *transb, int *m, int *n, int *k, float *alpha, float *a, int *lda, float *b, int *ldb, float *beta, float *c, int *ldc);

static void test_ssymm_basic(void) {
    TEST_SUITE("ssymm basic");

    TEST_CASE("small 2x2 multiply");
    {
        int m = 2, n = 2, k = 2;
        int lda = 2, ldb = 2, ldc = 2;
        char ta = 'N', tb = 'N';
        float alpha = (float)1.0, beta = (float)0.0;

        float a[] = {float(1), float(3), float(2), float(4)}; /* 2x2 col-major */
        float b[] = {float(5), float(7), float(6), float(8)};
        float c[4] = {float(0), float(0), float(0), float(0)};
        float expected[] = {float(17), float(39), float(23), float(53)}; /* A*B */

        sgemm_(&ta, &tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_float_array(c, expected, 4, (float)1e-6), "ssymm result");
    }
}

int main(void) {
    srand(42);
    test_ssymm_basic();
    print_test_summary("ssymm");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
