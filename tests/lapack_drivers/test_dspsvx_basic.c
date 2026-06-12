/* Deterministic tests for dspsvx_. */
#include "../test_common.h"

extern void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
                    double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork,
                    int *info);
extern void dsptrf_(char *uplo, int *n, double *ap, int *ipiv, int *info);

static void test_dspsvx_basic(void) {
    TEST_SUITE("dspsvx_ basic");

    TEST_CASE("Solves a 2x2 packed symmetric system with expert outputs");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {0.0, 0.0, 0.0};
        double b[2] = {6.0, 7.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dspsvx_ returns success");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dspsvx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dspsvx_ solves x[1]");
        ASSERT_EQ_DBL(b[0], 6.0, 0.0, "dspsvx_ leaves B[0] unchanged");
        ASSERT_EQ_DBL(b[1], 7.0, 0.0, "dspsvx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0, "dspsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "dspsvx_ reports a non-negative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dspsvx_ reports a non-negative backward error estimate");
    }

    TEST_CASE("Reuses a caller-supplied packed factorization");
    {
        char fact = 'F';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {4.0, 1.0, 3.0};
        double b[2] = {7.0, -1.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dsptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(factor_info, 0, "dsptrf_ produces the reusable packed factorization");

        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dspsvx_ accepts a caller-supplied factorization");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dspsvx_ solves reused x[0]");
        ASSERT_EQ_DBL(x[1], -1.0, 1.0e-12, "dspsvx_ solves reused x[1]");
    }

    TEST_CASE("Reports a singular factorization failure without clobbering X");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {0};
        double ap[1] = {0.0};
        double afp[1] = {0.0};
        double b[1] = {7.0};
        double x[1] = {123.0};
        double rcond = 3.0;
        double ferr[1] = {4.0};
        double berr[1] = {5.0};
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};

        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "dspsvx_ reports the failing first pivot");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dspsvx_ leaves X unchanged on factorization failure");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dspsvx_ clears the reciprocal condition estimate on failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {0.0, 0.0, 0.0};
        double b[2] = {6.0, 7.0};
        double x[2] = {123.0, 5.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, -11, "dspsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dspsvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_DBL(x[1], 5.0, 0.0, "dspsvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dspsvx_basic();
    print_test_summary("dspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
