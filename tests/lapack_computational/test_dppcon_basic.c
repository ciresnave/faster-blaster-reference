#include "../test_common.h"
#include <blas_reference.h>

static void test_dppcon_basic(void) {
    TEST_SUITE("dppcon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int iwork[1] = {0};
        double ap[1] = {0.0};
        double anorm = 5.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "dppcon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int iwork[1] = {0};
        double ap[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dppcon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int info = 0;
        int iwork[1] = {0};
        double ap[1] = {0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "dppcon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int info = 0;
        int iwork[1] = {0};
        double ap[1] = {2.0};
        double anorm = -1.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-4, info, "dppcon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int info = -1;
        int iwork[1] = {0};
        double ap[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0e-12, "dppcon rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double ap[3] = {2.0, 1.0, 3.0};
        double anorm = 0.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dppcon zero anorm rcond");
    }

    TEST_CASE("lower packed storage reads the diagonal from lower packed offsets");
    {
        char uplo = 'L';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        double ap[6] = {2.0, 99.0, 98.0, 4.0, 97.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon lower packed info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0E-12, "dppcon lower packed rcond");
    }

    TEST_CASE("upper packed storage reads the diagonal from upper packed offsets");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        double ap[6] = {2.0, 99.0, 4.0, 98.0, 97.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon upper packed info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0E-12, "dppcon upper packed rcond");
    }

    TEST_CASE("nonpositive packed diagonal leaves reciprocal condition number at zero");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        double ap[6] = {2.0, 99.0, 0.0, 98.0, 97.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon nonpositive packed diag info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dppcon nonpositive packed diag rcond");
    }

    TEST_CASE("large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double ap[3] = {2.0, 1.0, 3.0};
        double anorm = 0.25;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dppcon_(&uplo, &n, ap, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dppcon clamp info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "dppcon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_dppcon_basic();
    print_test_summary("dppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
