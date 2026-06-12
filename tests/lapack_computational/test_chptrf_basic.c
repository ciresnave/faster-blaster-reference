#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chptrf_basic(void) {
    TEST_SUITE("chptrf_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(-1, info, "chptrf invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(-2, info, "chptrf negative n");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "chptrf n=0 info");
    }

    TEST_CASE("Upper packed factorization records first zero pivot");
    {
        char uplo = 'U';
        int n = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(2, info, "chptrf singular upper info");
        ASSERT_EQ_INT(1, ipiv[0], "chptrf singular upper ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "chptrf singular upper ipiv1");
    }

    TEST_CASE("Lower packed factorization stores exact 2x2 LDL factors");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(1.0F, -1.0F), make_cf(3.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "chptrf lower info");
        ASSERT_EQ_INT(1, ipiv[0], "chptrf lower ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "chptrf lower ipiv1");
        ASSERT_EQ_FLT(4.0F, __real__ ap[0], 1.0E-6F, "chptrf lower d0 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[0], 1.0E-6F, "chptrf lower d0 imag");
        ASSERT_EQ_FLT(0.25F, __real__ ap[1], 1.0E-6F, "chptrf lower l10 real");
        ASSERT_EQ_FLT(-0.25F, __imag__ ap[1], 1.0E-6F, "chptrf lower l10 imag");
        ASSERT_EQ_FLT(2.5F, __real__ ap[2], 1.0E-6F, "chptrf lower d1 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[2], 1.0E-6F, "chptrf lower d1 imag");
    }

    TEST_CASE("Upper packed factorization stores exact 2x2 UDUH factors");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(3.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "chptrf upper info");
        ASSERT_EQ_INT(1, ipiv[0], "chptrf upper ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "chptrf upper ipiv1");
        ASSERT_EQ_FLT(10.0F / 3.0F, __real__ ap[0], 1.0E-5F, "chptrf upper d0 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[0], 1.0E-6F, "chptrf upper d0 imag");
        ASSERT_EQ_FLT(1.0F / 3.0F, __real__ ap[1], 1.0E-6F, "chptrf upper u01 real");
        ASSERT_EQ_FLT(1.0F / 3.0F, __imag__ ap[1], 1.0E-6F, "chptrf upper u01 imag");
        ASSERT_EQ_FLT(3.0F, __real__ ap[2], 1.0E-6F, "chptrf upper d1 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[2], 1.0E-6F, "chptrf upper d1 imag");
    }
}

int main(void) {
    srand(42);
    test_chptrf_basic();
    print_test_summary("chptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
