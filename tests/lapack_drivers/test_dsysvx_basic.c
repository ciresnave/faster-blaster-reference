#include "../test_common.h"

extern void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                    double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
                    int *lwork, int *iwork, int *info);

static void test_dsysvx_basic(void) {
    TEST_SUITE("dsysvx_ basic");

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
        ASSERT_EQ_INT(info, -1, "dsysvx rejects invalid fact");

        fact = 'N';
        uplo = 'X';
        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -2, "dsysvx rejects invalid uplo");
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
        double a[4] = {2.0, 0.0, 0.0, 5.0};
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double b[2] = {10.0, 15.0};
        double x[2] = {0.0, 0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[8] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -6, "dsysvx rejects too-small lda");

        lda = 2;
        ldaf = 1;
        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -8, "dsysvx rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -11, "dsysvx rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(info, -13, "dsysvx rejects too-small ldx");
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
        double a[9] = {2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0};
        double af[9] = {0.0};
        double b[3] = {10.0, 12.0, 16.0};
        double x[3] = {0.0, 0.0, 0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysvx workspace query info");
        ASSERT_EQ_DBL(work[0], 3.0, 1.0e-12, "dsysvx workspace query size");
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
        double a[1] = {0.0};
        double af[1] = {0.0};
        double b[1] = {0.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysvx quick return info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dsysvx quick return rcond");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "dsysvx quick return ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "dsysvx quick return berr");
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
        double a[4] = {2.0, 0.0, 0.0, 5.0};
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double b[4] = {10.0, 15.0, 6.0, 20.0};
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double rcond = -1.0;
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-1.0, -1.0};
        double work[8] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysvx solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "dsysvx pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "dsysvx pivot 2");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dsysvx rhs1 row1");
        ASSERT_EQ_DBL(x[1], 3.0, 1.0e-12, "dsysvx rhs1 row2");
        ASSERT_EQ_DBL(x[2], 3.0, 1.0e-12, "dsysvx rhs2 row1");
        ASSERT_EQ_DBL(x[3], 4.0, 1.0e-12, "dsysvx rhs2 row2");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dsysvx rcond");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "dsysvx ferr rhs1");
        ASSERT_EQ_DBL(ferr[1], 0.0, 1.0e-12, "dsysvx ferr rhs2");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "dsysvx berr rhs1");
        ASSERT_EQ_DBL(berr[1], 0.0, 1.0e-12, "dsysvx berr rhs2");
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
        double a[1] = {0.0};
        double af[1] = {0.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[4] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(info, 1, "dsysvx singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_dsysvx_basic();
    print_test_summary("dsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
