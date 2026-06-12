#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void dsysv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb,
                   double *work, int *lwork, int *info);

static void test_dsysv_basic(void) {
    TEST_SUITE("dsysv_ basic");

    TEST_CASE("Invalid arguments are rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int info = 0;
        double a[1] = {2.0};
        double b[1] = {10.0};
        double work[8] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dsysv rejects invalid uplo");

        uplo = 'U';
        n = -1;
        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dsysv rejects negative n");

        n = 1;
        nrhs = -1;
        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "dsysv rejects negative nrhs");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int lwork = 8;
        int ipiv[2] = {0, 0};
        int info = 0;
        double a[4] = {2.0, 0.0, 0.0, 5.0};
        double b[2] = {10.0, 15.0};
        double work[8] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "dsysv rejects too-small lda");

        lda = 2;
        ldb = 1;
        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "dsysv rejects too-small ldb");
    }

    TEST_CASE("Workspace query reports minimal workspace");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        int lda = 3;
        int ldb = 3;
        int lwork = -1;
        int ipiv[3] = {0, 0, 0};
        int info = -1;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0};
        double b[3] = {10.0, 12.0, 16.0};
        double work[1] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysv workspace query info");
        ASSERT_EQ_DBL(work[0], 3.0, 1.0e-12, "dsysv workspace query size");
    }

    TEST_CASE("Quick return accepts zero size");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double work[1] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysv quick return info");
    }

    TEST_CASE("Solve diagonal symmetric system with two right hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 8;
        int ipiv[2] = {0, 0};
        int info = -1;
        double a[4] = {2.0, 0.0, 0.0, 5.0};
        double b[4] = {10.0, 15.0, 6.0, 20.0};
        double work[8] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dsysv solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "dsysv pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "dsysv pivot 2");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "dsysv rhs1 row1");
        ASSERT_EQ_DBL(b[1], 3.0, 1.0e-12, "dsysv rhs1 row2");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0e-12, "dsysv rhs2 row1");
        ASSERT_EQ_DBL(b[3], 4.0, 1.0e-12, "dsysv rhs2 row2");
    }

    TEST_CASE("Singular factorization is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 4;
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {0.0};
        double b[1] = {10.0};
        double work[4] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "dsysv singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_dsysv_basic();
    print_test_summary("dsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
