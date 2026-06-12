/* Deterministic tests for ssytrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ssytrf_basic(void) {
    TEST_SUITE("ssytrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        const char uplo = 'X';
        const int n = 1;
        const int lda = 1;
        const int lwork = 1;
        int info = 0;
        float a[1] = {4.0F};
        int ipiv[1] = {0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "ssytrf rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        const char uplo = 'L';
        int n = -1;
        int lda = 1;
        const int lwork = 1;
        int info = 0;
        float a[1] = {4.0F};
        int ipiv[1] = {0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "ssytrf rejects negative n");

        n = 2;
        lda = 1;
        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "ssytrf rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        const char uplo = 'U';
        const int n = 2;
        const int lda = 2;
        int lwork = -1;
        int info = 0;
        float a[4] = {4.0F, 0.0F, 2.0F, 5.0F};
        int ipiv[2] = {0, 0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrf workspace query info");
        ASSERT_EQ_FLT(work[0], 2.0F, 1.0E-6F, "ssytrf workspace query size");

        lwork = 0;
        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "ssytrf rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        const char uplo = 'L';
        const int n = 0;
        const int lda = 1;
        const int lwork = 1;
        int info = -1;
        float a[1] = {0.0F};
        int ipiv[1] = {0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrf quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        const char uplo = 'L';
        const int n = 1;
        const int lda = 1;
        const int lwork = 1;
        int info = -1;
        float a[1] = {0.0F};
        int ipiv[1] = {0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "ssytrf singular diagonal info");
    }

    TEST_CASE("2x2 lower symmetric matrix factors into LDLT form");
    {
        const char uplo = 'L';
        const int n = 2;
        const int lda = 2;
        const int lwork = 1;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 0.0F, 5.0F};
        int ipiv[2] = {0, 0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrf lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "ssytrf lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "ssytrf lower pivot 1");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0E-6F, "ssytrf lower multiplier");
        ASSERT_EQ_FLT(a[3], 4.0F, 1.0E-6F, "ssytrf lower trailing diagonal");
    }

    TEST_CASE("2x2 upper symmetric matrix factors into UDTU form");
    {
        const char uplo = 'U';
        const int n = 2;
        const int lda = 2;
        const int lwork = 1;
        int info = -1;
        float a[4] = {4.0F, 0.0F, 2.0F, 5.0F};
        int ipiv[2] = {0, 0};
        float work[1] = {0.0F};

        ssytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "ssytrf upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "ssytrf upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "ssytrf upper pivot 1");
        ASSERT_EQ_FLT(a[0], 3.2F, 1.0E-6F, "ssytrf upper leading diagonal");
        ASSERT_EQ_FLT(a[2], 0.4F, 1.0E-6F, "ssytrf upper multiplier");
        ASSERT_EQ_FLT(a[3], 5.0F, 1.0E-6F, "ssytrf upper pivot diagonal");
    }
}

int main(void) {
    srand(42);
    test_ssytrf_basic();
    print_test_summary("ssytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
