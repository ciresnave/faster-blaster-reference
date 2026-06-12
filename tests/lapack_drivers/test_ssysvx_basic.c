#include "../test_common.h"

extern void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work,
                    int *lwork, int *iwork, int *info);

static void test_ssysvx_basic(void) {
    TEST_SUITE("ssysvx_ basic");

    TEST_CASE("Invalid fact and uplo are rejected");
    {
        char fact = 'X';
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
        int info = 0;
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
        ASSERT_EQ_INT(info, -1, "ssysvx rejects invalid fact");

        fact = 'N';
        uplo = 'X';
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -2, "ssysvx rejects invalid uplo");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int lwork = 8;
        int ipiv[2] = {0, 0};
        int iwork[8] = {0};
        int info = 0;
        float a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float b[2] = {10.0F, 15.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[8] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -6, "ssysvx rejects too-small lda");

        lda = 2;
        ldaf = 1;
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -8, "ssysvx rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -11, "ssysvx rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -13, "ssysvx rejects too-small ldx");
    }

    TEST_CASE("Workspace query reports minimal workspace");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        int lda = 3;
        int ldaf = 3;
        int ldb = 3;
        int ldx = 3;
        int lwork = -1;
        int ipiv[3] = {0, 0, 0};
        int iwork[8] = {0};
        int info = -1;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 3.0F, 0.0F, 0.0F, 0.0F, 4.0F};
        float af[9] = {0.0F};
        float b[3] = {10.0F, 12.0F, 16.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysvx workspace query info");
        ASSERT_EQ_FLT(work[0], 3.0F, 1.0e-5F, "ssysvx workspace query size");
    }

    TEST_CASE("Quick return accepts zero size");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int ipiv[1] = {0};
        int iwork[8] = {0};
        int info = -1;
        float a[1] = {0.0F};
        float af[1] = {0.0F};
        float b[1] = {0.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysvx quick return info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "ssysvx quick return rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "ssysvx quick return ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "ssysvx quick return berr");
    }

    TEST_CASE("Solve diagonal symmetric system with two right hand sides");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int lwork = 8;
        int ipiv[2] = {0, 0};
        int iwork[8] = {0};
        int info = -1;
        float a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float b[4] = {10.0F, 15.0F, 6.0F, 20.0F};
        float x[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rcond = -1.0F;
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-1.0F, -1.0F};
        float work[8] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysvx solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "ssysvx pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "ssysvx pivot 2");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "ssysvx rhs1 row1");
        ASSERT_EQ_FLT(x[1], 3.0F, 1.0e-5F, "ssysvx rhs1 row2");
        ASSERT_EQ_FLT(x[2], 3.0F, 1.0e-5F, "ssysvx rhs2 row1");
        ASSERT_EQ_FLT(x[3], 4.0F, 1.0e-5F, "ssysvx rhs2 row2");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "ssysvx rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "ssysvx ferr rhs1");
        ASSERT_EQ_FLT(ferr[1], 0.0F, 1.0e-6F, "ssysvx ferr rhs2");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "ssysvx berr rhs1");
        ASSERT_EQ_FLT(berr[1], 0.0F, 1.0e-6F, "ssysvx berr rhs2");
    }

    TEST_CASE("Singular factorization is surfaced as failure");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 4;
        int ipiv[1] = {0};
        int iwork[8] = {0};
        int info = -1;
        float a[1] = {0.0F};
        float af[1] = {0.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[4] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 1, "ssysvx singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_ssysvx_basic();
    print_test_summary("ssysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
