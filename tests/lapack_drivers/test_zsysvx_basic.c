#include "../test_common.h"

extern void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
                    int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
                    double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zsysvx_basic(void) {
    TEST_SUITE("zsysvx_ basic");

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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -1, "zsysvx rejects invalid fact");

        fact = 'N';
        uplo = 'X';
        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -2, "zsysvx rejects invalid uplo");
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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex af[4] = {0};
        double _Complex b[2] = {10.0 + (4.0 * _Complex_I), 15.0 - (5.0 * _Complex_I)};
        double _Complex x[2] = {0};
        double _Complex work[8] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -6, "zsysvx rejects too-small lda");

        lda = 2;
        ldaf = 1;
        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -8, "zsysvx rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -11, "zsysvx rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(info, -13, "zsysvx rejects too-small ldx");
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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[9] = {2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0};
        double _Complex af[9] = {0};
        double _Complex b[3] = {10.0, 12.0, 16.0};
        double _Complex x[3] = {0};
        double _Complex work[1] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysvx workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 3.0, 1.0e-12, "zsysvx workspace query size");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0e-12, "zsysvx workspace query imag");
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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysvx quick return info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zsysvx quick return rcond");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "zsysvx quick return ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "zsysvx quick return berr");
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
        double rcond = -1.0;
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-1.0, -1.0};
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex af[4] = {0};
        double _Complex b[4] = {10.0 + (4.0 * _Complex_I), 15.0 - (5.0 * _Complex_I), 6.0 - (2.0 * _Complex_I),
                                20.0 + (10.0 * _Complex_I)};
        double _Complex x[4] = {0};
        double _Complex work[8] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysvx solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "zsysvx pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "zsysvx pivot 2");
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zsysvx rhs1 row1 real");
        ASSERT_EQ_DBL(cimag(x[0]), 2.0, 1.0e-12, "zsysvx rhs1 row1 imag");
        ASSERT_EQ_DBL(creal(x[1]), 3.0, 1.0e-12, "zsysvx rhs1 row2 real");
        ASSERT_EQ_DBL(cimag(x[1]), -1.0, 1.0e-12, "zsysvx rhs1 row2 imag");
        ASSERT_EQ_DBL(creal(x[2]), 3.0, 1.0e-12, "zsysvx rhs2 row1 real");
        ASSERT_EQ_DBL(cimag(x[2]), -1.0, 1.0e-12, "zsysvx rhs2 row1 imag");
        ASSERT_EQ_DBL(creal(x[3]), 4.0, 1.0e-12, "zsysvx rhs2 row2 real");
        ASSERT_EQ_DBL(cimag(x[3]), 2.0, 1.0e-12, "zsysvx rhs2 row2 imag");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zsysvx rcond");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "zsysvx ferr rhs1");
        ASSERT_EQ_DBL(ferr[1], 0.0, 1.0e-12, "zsysvx ferr rhs2");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "zsysvx berr rhs1");
        ASSERT_EQ_DBL(berr[1], 0.0, 1.0e-12, "zsysvx berr rhs2");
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
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (4.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[4] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 1, "zsysvx singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_zsysvx_basic();
    print_test_summary("zsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
