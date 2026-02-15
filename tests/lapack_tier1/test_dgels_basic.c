
/* Auto-generated LAPACK driver test for dgesv_ */
#include "../test_common.h"
#include <stdio.h>

extern void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);

static void test_dgesv__basic(void) {
    TEST_SUITE("dgesv_ basic");
    TEST_CASE("Solve 2x2 linear system");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        int ipiv[2];
        int info = 0;
        double a[] = {double(3), double(1), double(1), double(2)}; /* [3 1;1 2] col-major */
        double b[] = {double(9), double(8)}; /* RHS */
        double expected[] = {double(2), double(3)};

        dgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "dgesv_ returned info==0");
        ASSERT_TRUE(compare_double_array(b, expected, n, (double)1e-6), "dgesv_ solution");
    }
}

int main(void) {
    srand(42);
    test_dgesv__basic();
    print_test_summary("dgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
