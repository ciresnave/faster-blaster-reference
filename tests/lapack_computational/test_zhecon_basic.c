/* Deterministic tests for zhecon_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zhecon_basic(void) {
    TEST_SUITE("zhecon_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex a[1] = {4.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "zhecon rejects invalid uplo");
    }

    TEST_CASE("Negative n is rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex a[1] = {4.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-2, info, "zhecon rejects negative n");
    }

    TEST_CASE("Too-small lda is rejected");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 1;
        int ipiv[2] = {1, 2};
        int info = 0;
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex a[2] = {4.0, 2.0};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-4, info, "zhecon rejects too-small lda");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        double anorm = -1.0;
        double rcond = -1.0;
        double _Complex a[1] = {4.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-6, info, "zhecon rejects negative anorm");
    }

    TEST_CASE("Quick return sets rcond to one");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        double anorm = 0.0;
        double rcond = -1.0;
        double _Complex a[1] = {0.0};
        double _Complex work[1] = {0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zhecon quick return succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zhecon quick return rcond");
    }

    TEST_CASE("Zero anorm returns zero rcond");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        double anorm = 0.0;
        double rcond = -1.0;
        double _Complex a[1] = {4.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zhecon zero anorm succeeds");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0E-12, "zhecon zero anorm rcond");
    }

    TEST_CASE("1x1 Hermitian estimate is exact");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex a[1] = {4.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zhecon 1x1 succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zhecon 1x1 exact rcond");
    }

    TEST_CASE("2x2 diagonal estimate uses smallest reciprocal pivot");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {1, 2};
        int info = -1;
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex a[4] = {4.0, 0.0, 0.0, 2.0};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zhecon 2x2 succeeds");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zhecon 2x2 rcond estimate");
    }

    TEST_CASE("Zero diagonal leaves rcond at zero");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        double anorm = 1.0;
        double rcond = -1.0;
        double _Complex a[1] = {0.0};
        double _Complex work[2] = {0.0, 0.0};

        zhecon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zhecon singular estimate returns without error");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0E-12, "zhecon singular rcond");
    }
}

int main(void) {
    srand(42);
    test_zhecon_basic();
    print_test_summary("zhecon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
