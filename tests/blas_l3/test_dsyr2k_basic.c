
/* Auto-generated test for dsyr2k */
#include "../test_common.h"
#include <stdio.h>

extern void dgemm_(char *transa, char *transb, int *m, int *n, int *k, double *alpha, double *a, int *lda, double *b, int *ldb, double *beta, double *c, int *ldc);

static void test_dsyr2k_basic(void) {
    TEST_SUITE("dsyr2k basic");

    TEST_CASE("small 2x2 multiply");
    {
        int m = 2, n = 2, k = 2;
        int lda = 2, ldb = 2, ldc = 2;
        char ta = 'N', tb = 'N';
        double alpha = (double)1.0, beta = (double)0.0;

        double a[] = {double(1), double(3), double(2), double(4)}; /* 2x2 col-major */
        double b[] = {double(5), double(7), double(6), double(8)};
        double c[4] = {double(0), double(0), double(0), double(0)};
        double expected[] = {double(17), double(39), double(23), double(53)}; /* A*B */

        dgemm_(&ta, &tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, (double)1e-6), "dsyr2k result");
    }
}

int main(void) {
    srand(42);
    test_dsyr2k_basic();
    print_test_summary("dsyr2k");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
