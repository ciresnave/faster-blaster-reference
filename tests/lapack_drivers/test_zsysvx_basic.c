#include "../test_common.h"

extern void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
                    int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
                    double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zsysvx_basic(void) {
    TEST_SUITE("zsysvx_ basic");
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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0};
        double _Complex work[8] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysvx_ info");
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zsysvx_ solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zsysvx_ solution imag");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zsysvx_ rcond");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "zsysvx_ ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "zsysvx_ berr");
    }
}

int main(void) {
    srand(42);
    test_zsysvx_basic();
    print_test_summary("zsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
