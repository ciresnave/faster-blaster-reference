#include "../test_common.h"

extern void ssysvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                     char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw,
                     float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                     float *params, float *work, int *iwork, int *info);

static void test_ssysvxx_basic(void) {
    TEST_SUITE("ssysvxx_ basic");
    TEST_CASE("Solve 1x1 diagonal symmetric system with expert-refined driver");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {0.0F};
        float s[1] = {1.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float rpvgrw = -1.0F;
        float berr[1] = {-1.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float work[32] = {0.0F};
        int iwork[32] = {0};

        ssysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysvxx_ info");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "ssysvxx_ solution");
    }
}

int main(void) {
    srand(42);
    test_ssysvxx_basic();
    print_test_summary("ssysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
