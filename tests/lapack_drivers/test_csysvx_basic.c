#include "../test_common.h"

extern void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                    int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float _Complex *work, int *lwork, int *info);

static void test_csysvx_basic(void) {
    TEST_SUITE("csysvx_ basic");
    TEST_CASE("Solve 1x1 diagonal system with expert driver");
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
        int info = -1;
        int ipiv[1] = {0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0};
        float _Complex work[8] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);

        ASSERT_EQ_INT(info, 0, "csysvx_ info");
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "csysvx_ solution real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "csysvx_ solution imag");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "csysvx_ rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "csysvx_ ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "csysvx_ berr");
    }
}

int main(void) {
    srand(42);
    test_csysvx_basic();
    print_test_summary("csysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
