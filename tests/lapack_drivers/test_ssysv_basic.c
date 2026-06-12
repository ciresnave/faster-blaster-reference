#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void ssysv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work,
                   int *lwork, int *info);

static void test_ssysv_basic(void) {
    TEST_SUITE("ssysv_ basic");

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
        float a[1] = {2.0F};
        float b[1] = {10.0F};
        float work[8] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "ssysv rejects invalid uplo");

        uplo = 'U';
        n = -1;
        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "ssysv rejects negative n");

        n = 1;
        nrhs = -1;
        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "ssysv rejects negative nrhs");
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
        float a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float b[2] = {10.0F, 15.0F};
        float work[8] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "ssysv rejects too-small lda");

        lda = 2;
        ldb = 1;
        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "ssysv rejects too-small ldb");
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
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 3.0F, 0.0F, 0.0F, 0.0F, 4.0F};
        float b[3] = {10.0F, 12.0F, 16.0F};
        float work[1] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysv workspace query info");
        ASSERT_EQ_FLT(work[0], 3.0F, 1.0e-5F, "ssysv workspace query size");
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
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float work[1] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysv quick return info");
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
        float a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float b[4] = {10.0F, 15.0F, 6.0F, 20.0F};
        float work[8] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ssysv solve info");
        ASSERT_EQ_INT(ipiv[0], 1, "ssysv pivot 1");
        ASSERT_EQ_INT(ipiv[1], 2, "ssysv pivot 2");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "ssysv rhs1 row1");
        ASSERT_EQ_FLT(b[1], 3.0F, 1.0e-5F, "ssysv rhs1 row2");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0e-5F, "ssysv rhs2 row1");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-5F, "ssysv rhs2 row2");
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
        float a[1] = {0.0F};
        float b[1] = {10.0F};
        float work[4] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "ssysv singular factorization info");
    }
}

int main(void) {
    srand(42);
    test_ssysv_basic();
    print_test_summary("ssysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
