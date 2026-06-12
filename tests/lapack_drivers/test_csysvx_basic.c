#include "../test_common.h"

extern void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                    int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float _Complex *work, int *lwork, int *info);

static void test_csysvx_basic(void) {
    TEST_SUITE("csysvx_ basic");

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
        int info = 0;
        int ipiv[1] = {0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -1, "csysvx rejects invalid fact");

        fact = 'N';
        uplo = 'X';
        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -2, "csysvx rejects invalid uplo");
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
        int info = 0;
        int ipiv[2] = {0, 0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex af[4] = {0};
        float _Complex b[2] = {10.0F + (4.0F * _Complex_I), 15.0F - (5.0F * _Complex_I)};
        float _Complex x[2] = {0};
        float _Complex work[8] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -6, "csysvx rejects too-small lda");

        lda = 2;
        ldaf = 1;
        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -8, "csysvx rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -11, "csysvx rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(info, -13, "csysvx rejects too-small ldx");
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
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 3.0F, 0.0F, 0.0F, 0.0F, 4.0F};
        float _Complex af[9] = {0};
        float _Complex b[3] = {10.0F, 12.0F, 16.0F};
        float _Complex x[3] = {0};
        float _Complex work[1] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);

        ASSERT_EQ_INT(info, 0, "csysvx workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 3.0F, 1.0e-5F, "csysvx workspace query size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0e-5F, "csysvx workspace query imag");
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
        int info = -1;
        int ipiv[1] = {0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);

        ASSERT_EQ_INT(info, 0, "csysvx quick return info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "csysvx quick return rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "csysvx quick return ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "csysvx quick return berr");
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
        int info = -1;
        int ipiv[2] = {0, 0};
        float rcond = -1.0F;
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-1.0F, -1.0F};
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex af[4] = {0};
        float _Complex b[4] = {10.0F + (4.0F * _Complex_I), 15.0F - (5.0F * _Complex_I), 6.0F - (2.0F * _Complex_I),
                               20.0F + (10.0F * _Complex_I)};
        float _Complex x[4] = {0};
        float _Complex work[8] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);

        ASSERT_EQ_INT(info, 0, "csysvx solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "csysvx pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "csysvx pivot 2");
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "csysvx rhs1 row1 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 2.0F, 1.0e-5F, "csysvx rhs1 row1 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 3.0F, 1.0e-5F, "csysvx rhs1 row2 real");
        ASSERT_EQ_FLT(cimagf(x[1]), -1.0F, 1.0e-5F, "csysvx rhs1 row2 imag");
        ASSERT_EQ_FLT(crealf(x[2]), 3.0F, 1.0e-5F, "csysvx rhs2 row1 real");
        ASSERT_EQ_FLT(cimagf(x[2]), -1.0F, 1.0e-5F, "csysvx rhs2 row1 imag");
        ASSERT_EQ_FLT(crealf(x[3]), 4.0F, 1.0e-5F, "csysvx rhs2 row2 real");
        ASSERT_EQ_FLT(cimagf(x[3]), 2.0F, 1.0e-5F, "csysvx rhs2 row2 imag");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "csysvx rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "csysvx ferr rhs1");
        ASSERT_EQ_FLT(ferr[1], 0.0F, 1.0e-6F, "csysvx ferr rhs2");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "csysvx berr rhs1");
        ASSERT_EQ_FLT(berr[1], 0.0F, 1.0e-6F, "csysvx berr rhs2");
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
        int info = -1;
        int ipiv[1] = {0};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (4.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[4] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);

        ASSERT_EQ_INT(info, 1, "csysvx singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_csysvx_basic();
    print_test_summary("csysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
