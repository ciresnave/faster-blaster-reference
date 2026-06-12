#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                   int *ldb, double _Complex *work, int *lwork, int *info);

static void test_zsysv_basic(void) {
    TEST_SUITE("zsysv_ basic");

    TEST_CASE("Invalid arguments are rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = 0;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zsysv rejects invalid uplo");

        uplo = 'U';
        n = -1;
        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zsysv rejects negative n");

        n = 1;
        nrhs = -1;
        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "zsysv rejects negative nrhs");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int ipiv[2] = {0, 0};
        int lwork = 8;
        int info = 0;
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex b[2] = {10.0 + (4.0 * _Complex_I), 15.0 - (5.0 * _Complex_I)};
        double _Complex work[8] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "zsysv rejects too-small lda");

        lda = 2;
        ldb = 1;
        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "zsysv rejects too-small ldb");
    }

    TEST_CASE("Workspace query reports minimal workspace");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        int lda = 3;
        int ldb = 3;
        int ipiv[3] = {0, 0, 0};
        int lwork = -1;
        int info = -1;
        double _Complex a[9] = {2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0};
        double _Complex b[3] = {10.0, 12.0, 16.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysv workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 3.0, 1.0e-12, "zsysv workspace query size");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0e-12, "zsysv workspace query imag");
    }

    TEST_CASE("Quick return accepts zero size");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysv quick return info");
    }

    TEST_CASE("Solve diagonal symmetric system with two right hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int lda = 2;
        int ldb = 2;
        int ipiv[2] = {0, 0};
        int lwork = 8;
        int info = -1;
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex b[4] = {10.0 + (4.0 * _Complex_I), 15.0 - (5.0 * _Complex_I), 6.0 - (2.0 * _Complex_I),
                                20.0 + (10.0 * _Complex_I)};
        double _Complex work[8] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zsysv solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "zsysv pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "zsysv pivot 2");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "zsysv rhs1 row1 real");
        ASSERT_EQ_DBL(cimag(b[0]), 2.0, 1.0e-12, "zsysv rhs1 row1 imag");
        ASSERT_EQ_DBL(creal(b[1]), 3.0, 1.0e-12, "zsysv rhs1 row2 real");
        ASSERT_EQ_DBL(cimag(b[1]), -1.0, 1.0e-12, "zsysv rhs1 row2 imag");
        ASSERT_EQ_DBL(creal(b[2]), 3.0, 1.0e-12, "zsysv rhs2 row1 real");
        ASSERT_EQ_DBL(cimag(b[2]), -1.0, 1.0e-12, "zsysv rhs2 row1 imag");
        ASSERT_EQ_DBL(creal(b[3]), 4.0, 1.0e-12, "zsysv rhs2 row2 real");
        ASSERT_EQ_DBL(cimag(b[3]), 2.0, 1.0e-12, "zsysv rhs2 row2 imag");
    }

    TEST_CASE("Singular factorization is surfaced as failure");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 4;
        int info = -1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (4.0 * _Complex_I)};
        double _Complex work[4] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "zsysv singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_zsysv_basic();
    print_test_summary("zsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
