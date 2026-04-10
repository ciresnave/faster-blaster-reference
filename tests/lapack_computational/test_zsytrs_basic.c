/* Test for zsytrs_ */
#include "../test_common.h"
#include <stdio.h>

extern void zsytrs_(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);

static void test_zsytrs_basic(void) {
    TEST_SUITE("zsytrs_ basic");
    TEST_CASE("Solve 1x1 diagonal system");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {1};
        int info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};

        zsytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsytrs_ info");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "zsytrs_ solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zsytrs_ solution imag");
    }
}

int main(void) {
    srand(42);
    test_zsytrs_basic();
    print_test_summary("zsytrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
