#include "../test_common.h"

extern void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                   int *ldb, double _Complex *work, int *lwork, int *info);

static void test_zsysv_basic(void) {
    TEST_SUITE("zsysv_ basic");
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
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zsysv_ info");
        ASSERT_EQ_INT(ipiv[0], 1, "zsysv_ pivot");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "zsysv_ solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zsysv_ solution imag");
    }
}

int main(void) {
    srand(42);
    test_zsysv_basic();
    print_test_summary("zsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
