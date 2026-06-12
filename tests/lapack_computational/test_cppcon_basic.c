#include "../test_common.h"
#include <blas_reference.h>

static void test_cppcon_basic(void) {
    TEST_SUITE("cppcon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        float _Complex ap[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "cppcon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        float _Complex ap[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "cppcon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int info = 0;
        float _Complex ap[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-2, info, "cppcon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int info = 0;
        float _Complex ap[1] = {2.0F};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-4, info, "cppcon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int info = -1;
        float _Complex ap[1] = {2.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cppcon rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        float _Complex ap[3] = {2.0F, 0.0F, 3.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cppcon zero anorm rcond");
    }

    TEST_CASE("lower packed storage reads the diagonal from lower packed offsets");
    {
        char uplo = 'L';
        int n = 3;
        int info = -1;
        float _Complex ap[6] = {2.0F, 0.0F, 0.0F, 4.0F, 0.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon lower packed info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cppcon lower packed rcond");
    }

    TEST_CASE("upper packed storage reads the diagonal from upper packed offsets");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        float _Complex ap[6] = {2.0F, 0.0F, 4.0F, 0.0F, 0.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon upper packed info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cppcon upper packed rcond");
    }

    TEST_CASE("nonpositive packed diagonal leaves reciprocal condition number at zero");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        float _Complex ap[6] = {2.0F, 0.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon nonpositive packed diag info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cppcon nonpositive packed diag rcond");
    }

    TEST_CASE("large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        float _Complex ap[3] = {2.0F, 0.0F, 2.0F};
        float anorm = 0.25F;
        float rcond = -1.0F;
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cppcon clamp info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-7F, "cppcon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_cppcon_basic();
    print_test_summary("cppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
