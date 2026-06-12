#include "../test_common.h"
#include <blas_reference.h>

static void test_spocon_basic(void) {
    TEST_SUITE("spocon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "spocon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "spocon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "spocon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {2.0F};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-5, info, "spocon negative anorm info");
    }

    TEST_CASE("Short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-4, info, "spocon short lda info");
    }

    TEST_CASE("1x1 estimate from Cholesky factor");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "spocon rcond");
    }

    TEST_CASE("Zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spocon zero anorm rcond");
    }

    TEST_CASE("Lower factor 2x2 estimate matches the column-sum solve path");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon lower 2x2 info");
        ASSERT_EQ_FLT(rcond, 0.2857143F, 1.0E-6F, "spocon lower 2x2 rcond");
    }

    TEST_CASE("Upper factor 2x2 estimate matches the column-sum solve path");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 77.0F, 1.0F, 2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon upper 2x2 info");
        ASSERT_EQ_FLT(rcond, 0.2857143F, 1.0E-6F, "spocon upper 2x2 rcond");
    }

    TEST_CASE("Zero diagonal in the factor leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float a[4] = {2.0F, 1.0F, 99.0F, 0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon singular factor info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spocon singular factor rcond");
    }

    TEST_CASE("Large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {2.0F};
        float anorm = 0.25F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spocon_(&uplo, &n, a, &lda, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spocon clamp info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "spocon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_spocon_basic();
    print_test_summary("spocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
