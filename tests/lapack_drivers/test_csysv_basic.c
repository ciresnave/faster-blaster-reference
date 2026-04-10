#include "../test_common.h"

extern void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                   int *ldb, float _Complex *work, int *lwork, int *info);

static void test_csysv_basic(void) {
    TEST_SUITE("csysv_ basic");
    TEST_CASE("Solve 1x1 diagonal system");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "csysv_ info");
        ASSERT_EQ_INT(ipiv[0], 1, "csysv_ pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "csysv_ solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "csysv_ solution imag");
    }
}

int main(void) {
    srand(42);
    test_csysv_basic();
    print_test_summary("csysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
