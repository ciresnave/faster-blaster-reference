#include "../test_common.h"
#include <blas_reference.h>

static void test_zppcon_basic(void) {
    TEST_SUITE("zppcon_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        double _Complex ap[1] = {0.0};
        double anorm = 5.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zppcon n=0 rcond");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        double _Complex ap[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-1, info, "zppcon invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int info = 0;
        double _Complex ap[1] = {0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-2, info, "zppcon negative n info");
    }

    TEST_CASE("Negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int info = 0;
        double _Complex ap[1] = {2.0};
        double anorm = -1.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(-4, info, "zppcon negative anorm info");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int info = -1;
        double _Complex ap[1] = {2.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0e-12, "zppcon rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        double _Complex ap[3] = {2.0, 0.0, 3.0};
        double anorm = 0.0;
        double rcond = -1.0;
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zppcon zero anorm rcond");
    }

    TEST_CASE("lower packed storage reads the diagonal from lower packed offsets");
    {
        char uplo = 'L';
        int n = 3;
        int info = -1;
        double _Complex ap[6] = {2.0, 0.0, 0.0, 4.0, 0.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double rwork[3] = {0.0, 0.0, 0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon lower packed info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zppcon lower packed rcond");
    }

    TEST_CASE("upper packed storage reads the diagonal from upper packed offsets");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        double _Complex ap[6] = {2.0, 0.0, 4.0, 0.0, 0.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double rwork[3] = {0.0, 0.0, 0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon upper packed info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zppcon upper packed rcond");
    }

    TEST_CASE("nonpositive packed diagonal leaves reciprocal condition number at zero");
    {
        char uplo = 'U';
        int n = 3;
        int info = -1;
        double _Complex ap[6] = {2.0, 0.0, 0.0, 0.0, 0.0, 5.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double rwork[3] = {0.0, 0.0, 0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon nonpositive packed diag info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zppcon nonpositive packed diag rcond");
    }

    TEST_CASE("large estimate is clamped to one");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        double _Complex ap[3] = {2.0, 0.0, 2.0};
        double anorm = 0.25;
        double rcond = -1.0;
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zppcon_(&uplo, &n, ap, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zppcon clamp info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zppcon clamp rcond");
    }
}

int main(void) {
    srand(42);
    test_zppcon_basic();
    print_test_summary("zppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
