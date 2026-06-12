/* Deterministic tests for checon_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_checon_basic(void) {
    TEST_SUITE("checon_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {4.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "checon rejects invalid uplo");
    }

    TEST_CASE("Negative n is rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {4.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-2, info, "checon rejects negative n");
    }

    TEST_CASE("Too-small lda is rejected");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 1;
        int ipiv[2] = {1, 2};
        int info = 0;
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex a[2] = {4.0F, 2.0F};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-4, info, "checon rejects too-small lda");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = 0;
        float anorm = -1.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {4.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-6, info, "checon rejects negative anorm");
    }

    TEST_CASE("Quick return sets rcond to one");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "checon quick return succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "checon quick return rcond");
    }

    TEST_CASE("Zero anorm returns zero rcond");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {4.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "checon zero anorm succeeds");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0E-7F, "checon zero anorm rcond");
    }

    TEST_CASE("1x1 Hermitian estimate is exact");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {4.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "checon 1x1 succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "checon 1x1 exact rcond");
    }

    TEST_CASE("2x2 diagonal estimate uses smallest reciprocal pivot");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {1, 2};
        int info = -1;
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex a[4] = {4.0F, 0.0F, 0.0F, 2.0F};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "checon 2x2 succeeds");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-6F, "checon 2x2 rcond estimate");
    }

    TEST_CASE("Zero diagonal leaves rcond at zero");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int ipiv[1] = {1};
        int info = -1;
        float anorm = 1.0F;
        float rcond = -1.0F;
        float _Complex a[1] = {0.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        checon_(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "checon singular estimate returns without error");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0E-7F, "checon singular rcond");
    }
}

int main(void) {
    srand(42);
    test_checon_basic();
    print_test_summary("checon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
