
/* Auto-generated LAPACK driver test for sgesv_ */
#include "../test_common.h"
#include <stdio.h>

extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);

static void test_sgesv__basic(void) {
    TEST_SUITE("sgesv_ basic");
    TEST_CASE("Solve 2x2 linear system");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        int ipiv[2];
        int info = 0;
        float a[] = {float(3), float(1), float(1), float(2)}; /* [3 1;1 2] col-major */
        float b[] = {float(9), float(8)}; /* RHS */
        float expected[] = {float(2), float(3)};

        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "sgesv_ returned info==0");
        ASSERT_TRUE(compare_float_array(b, expected, n, (float)1e-6), "sgesv_ solution");
    }
}

int main(void) {
    srand(42);
    test_sgesv__basic();
    print_test_summary("sgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
