#include "../test_common.h"

extern void dsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                     char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw,
                     double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                     double *params, double *work, int *iwork, int *info);

static void test_dsysvxx_basic(void) {
    TEST_SUITE("dsysvxx_ basic");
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
        double a[1] = {2.0};
        double af[1] = {0.0};
        double s[1] = {1.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double rpvgrw = -1.0;
        double berr[1] = {-1.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double work[32] = {0.0};
        int iwork[32] = {0};

        dsysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysvxx_ info");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dsysvxx_ solution");
        ASSERT_TRUE(rcond > 0.0, "dsysvxx_ rcond positive");
    }
}

int main(void) {
    srand(42);
    test_dsysvxx_basic();
    print_test_summary("dsysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
