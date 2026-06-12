/* Deterministic tests for sspsvx_. */
#include "../test_common.h"

extern void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb,
                    float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
extern void ssptrf_(char *uplo, int *n, float *ap, int *ipiv, int *info);

static void test_sspsvx_basic(void) {
    TEST_SUITE("sspsvx_ basic");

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
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {0.0F, 0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sspsvx_ returns success");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sspsvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sspsvx_ solves x[1]");
        ASSERT_EQ_FLT(b[0], 6.0F, 0.0F, "sspsvx_ leaves B[0] unchanged");
        ASSERT_EQ_FLT(b[1], 7.0F, 0.0F, "sspsvx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0F, "sspsvx_ reports a positive reciprocal condition estimate");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 0.0F, "sspsvx_ reports zero forward error in the reduced path");
        ASSERT_EQ_FLT(berr[0], 0.0F, 0.0F, "sspsvx_ reports zero backward error in the reduced path");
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
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {7.0F, -1.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        ssptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(factor_info, 0, "ssptrf_ produces the reusable packed factorization");

        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sspsvx_ accepts a caller-supplied factorization");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-5F, "sspsvx_ solves reused x[0]");
        ASSERT_EQ_FLT(x[1], -1.0F, 1.0e-5F, "sspsvx_ solves reused x[1]");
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
        float ap[1] = {0.0F};
        float afp[1] = {0.0F};
        float b[1] = {7.0F};
        float x[1] = {123.0F};
        float rcond = 3.0F;
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[1] = {0};

        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "sspsvx_ reports the failing first pivot");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sspsvx_ leaves X unchanged on factorization failure");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sspsvx_ clears the reciprocal condition estimate on failure");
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
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {0.0F, 0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {123.0F, 5.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, -11, "sspsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sspsvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_FLT(x[1], 5.0F, 0.0F, "sspsvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sspsvx_basic();
    print_test_summary("sspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
