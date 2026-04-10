#include "../test_common.h"

extern void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                    double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
                    int *lwork, int *iwork, int *info);

static void test_dsysvx_basic(void) {
    TEST_SUITE("dsysvx_ basic");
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
        double a[1] = {2.0};
        double af[1] = {0.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[8] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysvx_ info");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dsysvx_ solution");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dsysvx_ rcond");
    }
}

int main(void) {
    srand(42);
    test_dsysvx_basic();
    print_test_summary("dsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
