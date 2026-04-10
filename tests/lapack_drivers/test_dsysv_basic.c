#include "../test_common.h"

extern void dsysv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb,
                   double *work, int *lwork, int *info);

static void test_dsysv_basic(void) {
    TEST_SUITE("dsysv_ basic");
    TEST_CASE("Solve 1x1 diagonal symmetric system");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};
        double work[8] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysv_ info");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "dsysv_ solution");
    }
}

int main(void) {
    srand(42);
    test_dsysv_basic();
    print_test_summary("dsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
