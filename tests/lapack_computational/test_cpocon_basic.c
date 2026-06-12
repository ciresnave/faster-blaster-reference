#include "../test_common.h"
#include <blas_reference.h>

static void test_cpocon_basic(void) {
    TEST_SUITE("cpocon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpocon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "cpocon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "cpocon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-2, info, "cpocon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {2.0F};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-5, info, "cpocon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpocon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cpocon rcond");
    }
}

int main(void) {
    srand(42);
    test_cpocon_basic();
    print_test_summary("cpocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
