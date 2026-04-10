/* Test for csytrs_ */
#include "../test_common.h"
#include <stdio.h>

extern void csytrs_(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);

static void test_csytrs_basic(void) {
    TEST_SUITE("csytrs_ basic");
    TEST_CASE("Solve 1x1 diagonal system");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {1};
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};

        csytrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csytrs_ info");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "csytrs_ solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "csytrs_ solution imag");
    }
}

int main(void) {
    srand(42);
    test_csytrs_basic();
    print_test_summary("csytrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
