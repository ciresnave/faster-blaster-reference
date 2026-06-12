#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhpcon_basic(void) {
    TEST_SUITE("zhpcon_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "zhpcon invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "zhpcon negative n");
    }

    TEST_CASE("Negative anorm returns argument error");
    {
        char uplo = 'U';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double anorm = -1.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-5, info, "zhpcon negative anorm");
    }

    TEST_CASE("Quick return for n=0 yields unit reciprocal condition");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(0.0, 0.0)};
        double anorm = 1.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpcon n=0 info");
        ASSERT_EQ_DBL(1.0, rcond, 1.0E-12, "zhpcon n=0 rcond");
    }

    TEST_CASE("Zero anorm returns zero reciprocal condition");
    {
        char uplo = 'U';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double anorm = 0.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpcon zero anorm info");
        ASSERT_EQ_DBL(0.0, rcond, 1.0E-12, "zhpcon zero anorm rcond");
    }

    TEST_CASE("Exact 1x1 packed factorization returns unit reciprocal condition");
    {
        char uplo = 'U';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[1] = {make_cd(0.0, 0.0)};
        double rwork[1] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpcon 1x1 info");
        ASSERT_EQ_DBL(1.0, rcond, 1.0E-12, "zhpcon 1x1 rcond");
    }

    TEST_CASE("Upper packed diagonal estimate matches a 2x2 diagonal system");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double rwork[2] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpcon upper 2x2 info");
        ASSERT_EQ_DBL(0.5, rcond, 1.0E-12, "zhpcon upper 2x2 rcond");
    }

    TEST_CASE("Lower packed zero diagonal keeps reciprocal condition at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};
        double rwork[2] = {0.0};

        zhpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpcon singular lower info");
        ASSERT_EQ_DBL(0.0, rcond, 1.0E-12, "zhpcon singular lower rcond");
    }
}

int main(void) {
    srand(42);
    test_zhpcon_basic();
    print_test_summary("zhpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
