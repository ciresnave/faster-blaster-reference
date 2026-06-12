#include "../test_common.h"
#include <blas_reference.h>

static void test_sppcon_basic(void) {
    TEST_SUITE("sppcon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int iwork[1] = {0};
        float ap[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "sppcon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int iwork[1] = {0};
        float ap[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "sppcon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int info = 0;
        int iwork[1] = {0};
        float ap[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "sppcon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int info = 0;
        int iwork[1] = {0};
        float ap[1] = {2.0F};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-4, info, "sppcon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int info = -1;
        int iwork[1] = {0};
        float ap[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0E-7F, "sppcon rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sppcon zero anorm rcond");
    }

    TEST_CASE("lower packed storage reads the diagonal from lower packed offsets");
    {
        char uplo = 'L';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        float ap[6] = {2.0F, 99.0F, 98.0F, 4.0F, 97.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon lower packed info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0E-7F, "sppcon lower packed rcond");
    }

    TEST_CASE("upper packed storage reads the diagonal from upper packed offsets");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        float ap[6] = {2.0F, 99.0F, 4.0F, 98.0F, 97.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon upper packed info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0E-7F, "sppcon upper packed rcond");
    }

    TEST_CASE("nonpositive packed diagonal leaves reciprocal condition number at zero");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        float ap[6] = {2.0F, 99.0F, 0.0F, 98.0F, 97.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon nonpositive packed diag info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sppcon nonpositive packed diag rcond");
    }

    TEST_CASE("large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float anorm = 0.25F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        sppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sppcon clamp info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "sppcon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_sppcon_basic();
    print_test_summary("sppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
