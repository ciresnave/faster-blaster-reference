/* Deterministic tests for ssytrd_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ssytrd_basic(void) {
    TEST_SUITE("ssytrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {5.0F};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "ssytrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[4] = {5.0F, 0.0F, 0.0F, 6.0F};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "ssytrd rejects negative n");

        n = 2;
        lda = 1;
        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "ssytrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        float a[9] = {0.0F};
        float d[3] = {0.0F, 0.0F, 0.0F};
        float e[2] = {0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrd workspace query info");
        ASSERT_EQ_FLT(work[0], 96.0F, 1.0E-5F, "ssytrd workspace query size");

        lwork = 2;
        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "ssytrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float work[1] = {0.0F};

        ssytrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float a[1] = {5.0F};
        float d[1] = {0.0F};
        float e[1] = {-1.0F};
        float tau[1] = {-1.0F};
        float work[1] = {0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrd 1x1 info");
        ASSERT_EQ_FLT(d[0], 5.0F, 1.0E-6F, "ssytrd 1x1 diagonal");
    }

    TEST_CASE("2x2 upper symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float a[4] = {4.0F, 0.0F, 1.5F, 3.0F};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tau[1] = {9.0F};
        float work[2] = {0.0F, 0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrd upper 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "ssytrd upper d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "ssytrd upper d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "ssytrd upper e0");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0E-6F, "ssytrd upper tau");
    }

    TEST_CASE("2x2 lower symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        float a[4] = {4.0F, 1.5F, 0.0F, 3.0F};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tau[1] = {9.0F};
        float work[2] = {0.0F, 0.0F};

        ssytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrd lower 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0E-6F, "ssytrd lower d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "ssytrd lower d1");
        ASSERT_EQ_FLT(e[0], 1.5F, 1.0E-6F, "ssytrd lower e0");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0E-6F, "ssytrd lower tau");
    }
}

int main(void) {
    srand(42);
    test_ssytrd_basic();
    print_test_summary("ssytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
