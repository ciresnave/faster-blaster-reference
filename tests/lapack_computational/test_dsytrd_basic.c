/* Deterministic tests for dsytrd_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dsytrd_basic(void) {
    TEST_SUITE("dsytrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {5.0};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dsytrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[4] = {5.0, 0.0, 0.0, 6.0};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dsytrd rejects negative n");

        n = 2;
        lda = 1;
        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dsytrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        double a[9] = {0.0};
        double d[3] = {0.0, 0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrd workspace query info");
        ASSERT_EQ_DBL(work[0], 96.0, 1.0E-12, "dsytrd workspace query size");

        lwork = 2;
        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "dsytrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double work[1] = {0.0};

        dsytrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double a[1] = {5.0};
        double d[1] = {0.0};
        double e[1] = {-1.0};
        double tau[1] = {-1.0};
        double work[1] = {0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrd 1x1 info");
        ASSERT_EQ_DBL(d[0], 5.0, 1.0E-12, "dsytrd 1x1 diagonal");
    }

    TEST_CASE("2x2 upper symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double a[4] = {4.0, 0.0, 1.5, 3.0};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tau[1] = {9.0};
        double work[2] = {0.0, 0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrd upper 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "dsytrd upper d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dsytrd upper d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "dsytrd upper e0");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0E-12, "dsytrd upper tau");
    }

    TEST_CASE("2x2 lower symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double a[4] = {4.0, 1.5, 0.0, 3.0};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tau[1] = {9.0};
        double work[2] = {0.0, 0.0};

        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dsytrd lower 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0E-12, "dsytrd lower d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dsytrd lower d1");
        ASSERT_EQ_DBL(e[0], 1.5, 1.0E-12, "dsytrd lower e0");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0E-12, "dsytrd lower tau");
    }
}

int main(void) {
    srand(42);
    test_dsytrd_basic();
    print_test_summary("dsytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
