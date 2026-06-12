#include "../test_common.h"
#include <blas_reference.h>

static void test_dpocon_basic(void) {
    TEST_SUITE("dpocon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {0.0};
        double anorm = 5.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "dpocon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dpocon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "dpocon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double anorm = -1.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-5, info, "dpocon negative anorm info");
    }

    TEST_CASE("Short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        double a[4] = {2.0, 1.0, 99.0, 2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-4, info, "dpocon short lda info");
    }

    TEST_CASE("1x1 estimate from Cholesky factor");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "dpocon rcond");
    }

    TEST_CASE("Zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {2.0, 1.0, 99.0, 2.0};
        double anorm = 0.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpocon zero anorm rcond");
    }

    TEST_CASE("Lower factor 2x2 estimate matches the column-sum solve path");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {2.0, 1.0, 99.0, 2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon lower 2x2 info");
        ASSERT_EQ_DBL(rcond, 0.2857142857142857, 1.0E-12, "dpocon lower 2x2 rcond");
    }

    TEST_CASE("Upper factor 2x2 estimate matches the column-sum solve path");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {2.0, 77.0, 1.0, 2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon upper 2x2 info");
        ASSERT_EQ_DBL(rcond, 0.2857142857142857, 1.0E-12, "dpocon upper 2x2 rcond");
    }

    TEST_CASE("Zero diagonal in the factor leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {2.0, 1.0, 99.0, 0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon singular factor info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpocon singular factor rcond");
    }

    TEST_CASE("Large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double anorm = 0.25;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpocon clamp info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "dpocon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_dpocon_basic();
    print_test_summary("dpocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
