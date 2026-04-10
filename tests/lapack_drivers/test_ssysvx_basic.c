#include "../test_common.h"

extern void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work,
                    int *lwork, int *iwork, int *info);

static void test_ssysvx_basic(void) {
    TEST_SUITE("ssysvx_ basic");
    TEST_CASE("Solve 1x1 diagonal symmetric system with expert driver");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int iwork[8] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {0.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[8] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysvx_ info");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "ssysvx_ solution");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "ssysvx_ rcond");
    }
}

int main(void) {
    srand(42);
    test_ssysvx_basic();
    print_test_summary("ssysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
