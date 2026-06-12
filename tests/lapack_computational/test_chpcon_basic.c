#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chpcon_basic(void) {
    TEST_SUITE("chpcon_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "chpcon invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "chpcon negative n");
    }

    TEST_CASE("Negative anorm returns argument error");
    {
        char uplo = 'U';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(-5, info, "chpcon negative anorm");
    }

    TEST_CASE("Quick return for n=0 yields unit reciprocal condition");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        float anorm = 1.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpcon n=0 info");
        ASSERT_EQ_FLT(1.0F, rcond, 1.0E-7F, "chpcon n=0 rcond");
    }

    TEST_CASE("Zero anorm returns zero reciprocal condition");
    {
        char uplo = 'U';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpcon zero anorm info");
        ASSERT_EQ_FLT(0.0F, rcond, 1.0E-7F, "chpcon zero anorm rcond");
    }

    TEST_CASE("Exact 1x1 packed factorization returns unit reciprocal condition");
    {
        char uplo = 'U';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpcon 1x1 info");
        ASSERT_EQ_FLT(1.0F, rcond, 1.0E-7F, "chpcon 1x1 rcond");
    }

    TEST_CASE("Upper packed diagonal estimate matches a 2x2 diagonal system");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float rwork[2] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpcon upper 2x2 info");
        ASSERT_EQ_FLT(0.5F, rcond, 1.0E-6F, "chpcon upper 2x2 rcond");
    }

    TEST_CASE("Lower packed zero diagonal keeps reciprocal condition at zero");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float rwork[2] = {0.0F};

        chpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpcon singular lower info");
        ASSERT_EQ_FLT(0.0F, rcond, 1.0E-7F, "chpcon singular lower rcond");
    }
}

int main(void) {
    srand(42);
    test_chpcon_basic();
    print_test_summary("chpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
