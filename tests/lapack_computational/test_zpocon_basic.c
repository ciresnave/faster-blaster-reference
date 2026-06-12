#include "../test_common.h"
#include <blas_reference.h>

static void test_zpocon_basic(void) {
    TEST_SUITE("zpocon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {0.0};
        double anorm = 5.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpocon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zpocon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "zpocon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-2, info, "zpocon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {2.0};
        double anorm = -1.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-5, info, "zpocon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpocon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zpocon rcond");
    }
}

int main(void) {
    srand(42);
    test_zpocon_basic();
    print_test_summary("zpocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
