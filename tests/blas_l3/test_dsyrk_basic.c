
/* Auto-generated test for dsyrk */
#include "../test_common.h"
#include <stdio.h>

extern void dsyrk_(char *uplo, char *trans, int *n, int *k, double *alpha, double *a, int *lda, double *beta, double *c,
                   int *ldc);

static void test_dsyrk_basic(void) {
    TEST_SUITE("dsyrk basic");

    TEST_CASE("small 2x2 symmetric rank-k");
    {
        int n = 2, k = 2, lda = 2, ldc = 2;
        char uplo = 'U';
        char trans = 'N';
        double alpha = 1.0, beta = 0.0;

        /* A = [1 2; 3 4] (col-major: 1,3,2,4) */
        double a[] = {1.0, 3.0, 2.0, 4.0}; /* 2x2 col-major */
        double c[4] = {0.0, 0.0, 0.0, 0.0};
        /* Expected C = A * A^T upper triangular part only (uplo='U')
         * Full: [[5,11],[11,25]], but only upper tri is set, lower stays 0 */
        double expected[] = {5.0, 0.0, 11.0, 25.0};

        dsyrk_(&uplo, &trans, &n, &k, &alpha, a, &lda, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1e-12), "dsyrk result");
    }
}

int main(void) {
    srand(42);
    test_dsyrk_basic();
    print_test_summary("dsyrk");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
