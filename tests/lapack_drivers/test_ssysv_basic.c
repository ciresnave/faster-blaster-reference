#include "../test_common.h"

extern void ssysv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work,
                   int *lwork, int *info);

static void test_ssysv_basic(void) {
    TEST_SUITE("ssysv_ basic");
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
        float a[1] = {2.0F};
        float b[1] = {10.0F};
        float work[8] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysv_ info");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "ssysv_ solution");
    }
}

int main(void) {
    srand(42);
    test_ssysv_basic();
    print_test_summary("ssysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
