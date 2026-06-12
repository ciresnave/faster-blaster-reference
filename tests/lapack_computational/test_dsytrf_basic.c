/* Deterministic tests for dsytrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dsytrf_basic(void) {
    TEST_SUITE("dsytrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        const char uplo = 'X';
        const int n = 1;
        const int lda = 1;
        const int lwork = 1;
        int info = 0;
        double a[1] = {4.0};
        int ipiv[1] = {0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dsytrf rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        const char uplo = 'L';
        int n = -1;
        int lda = 1;
        const int lwork = 1;
        int info = 0;
        double a[1] = {4.0};
        int ipiv[1] = {0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dsytrf rejects negative n");

        n = 2;
        lda = 1;
        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dsytrf rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        const char uplo = 'U';
        const int n = 2;
        const int lda = 2;
        int lwork = -1;
        int info = 0;
        double a[4] = {4.0, 0.0, 2.0, 5.0};
        int ipiv[2] = {0, 0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrf workspace query info");
        ASSERT_EQ_DBL(work[0], 2.0, 1.0E-12, "dsytrf workspace query size");

        lwork = 0;
        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "dsytrf rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        const char uplo = 'L';
        const int n = 0;
        const int lda = 1;
        const int lwork = 1;
        int info = -1;
        double a[1] = {0.0};
        int ipiv[1] = {0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrf quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        const char uplo = 'L';
        const int n = 1;
        const int lda = 1;
        const int lwork = 1;
        int info = -1;
        double a[1] = {0.0};
        int ipiv[1] = {0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "dsytrf singular diagonal info");
    }

    TEST_CASE("2x2 lower symmetric matrix factors into LDLT form");
    {
        const char uplo = 'L';
        const int n = 2;
        const int lda = 2;
        const int lwork = 1;
        int info = -1;
        double a[4] = {4.0, 2.0, 0.0, 5.0};
        int ipiv[2] = {0, 0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrf lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "dsytrf lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "dsytrf lower pivot 1");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0E-12, "dsytrf lower multiplier");
        ASSERT_EQ_DBL(a[3], 4.0, 1.0E-12, "dsytrf lower trailing diagonal");
    }

    TEST_CASE("2x2 upper symmetric matrix factors into UDTU form");
    {
        const char uplo = 'U';
        const int n = 2;
        const int lda = 2;
        const int lwork = 1;
        int info = -1;
        double a[4] = {4.0, 0.0, 2.0, 5.0};
        int ipiv[2] = {0, 0};
        double work[1] = {0.0};

        dsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrf upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "dsytrf upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "dsytrf upper pivot 1");
        ASSERT_EQ_DBL(a[0], 3.2, 1.0E-12, "dsytrf upper leading diagonal");
        ASSERT_EQ_DBL(a[2], 0.4, 1.0E-12, "dsytrf upper multiplier");
        ASSERT_EQ_DBL(a[3], 5.0, 1.0E-12, "dsytrf upper pivot diagonal");
    }
}

int main(void) {
    srand(42);
    test_dsytrf_basic();
    print_test_summary("dsytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
