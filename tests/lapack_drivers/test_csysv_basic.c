#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                   int *ldb, float _Complex *work, int *lwork, int *info);

static void test_csysv_basic(void) {
    TEST_SUITE("csysv_ basic");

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
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "csysv rejects invalid uplo");

        uplo = 'U';
        n = -1;
        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "csysv rejects negative n");

        n = 1;
        nrhs = -1;
        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "csysv rejects negative nrhs");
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
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex b[2] = {10.0F + (4.0F * _Complex_I), 15.0F - (5.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "csysv rejects too-small lda");

        lda = 2;
        ldb = 1;
        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "csysv rejects too-small ldb");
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
        float _Complex a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 3.0F, 0.0F, 0.0F, 0.0F, 4.0F};
        float _Complex b[3] = {10.0F, 12.0F, 16.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "csysv workspace query info");
        ASSERT_EQ_FLT(crealf(work[0]), 3.0F, 1.0e-5F, "csysv workspace query size");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0e-5F, "csysv workspace query imag");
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
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "csysv quick return info");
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
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex b[4] = {10.0F + (4.0F * _Complex_I), 15.0F - (5.0F * _Complex_I), 6.0F - (2.0F * _Complex_I),
                               20.0F + (10.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "csysv solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "csysv pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "csysv pivot 2");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "csysv rhs1 row1 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 2.0F, 1.0e-5F, "csysv rhs1 row1 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 3.0F, 1.0e-5F, "csysv rhs1 row2 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -1.0F, 1.0e-5F, "csysv rhs1 row2 imag");
        ASSERT_EQ_FLT(crealf(b[2]), 3.0F, 1.0e-5F, "csysv rhs2 row1 real");
        ASSERT_EQ_FLT(cimagf(b[2]), -1.0F, 1.0e-5F, "csysv rhs2 row1 imag");
        ASSERT_EQ_FLT(crealf(b[3]), 4.0F, 1.0e-5F, "csysv rhs2 row2 real");
        ASSERT_EQ_FLT(cimagf(b[3]), 2.0F, 1.0e-5F, "csysv rhs2 row2 imag");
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
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (4.0F * _Complex_I)};
        float _Complex work[4] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "csysv singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_csysv_basic();
    print_test_summary("csysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
