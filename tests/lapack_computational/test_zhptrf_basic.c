#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhptrf_basic(void) {
    TEST_SUITE("zhptrf_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(-1, info, "zhptrf invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(-2, info, "zhptrf negative n");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex ap[1] = {make_cd(0.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "zhptrf n=0 info");
    }

    TEST_CASE("Upper packed factorization records first zero pivot");
    {
        char uplo = 'U';
        int n = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(2, info, "zhptrf singular upper info");
        ASSERT_EQ_INT(1, ipiv[0], "zhptrf singular upper ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "zhptrf singular upper ipiv1");
    }

    TEST_CASE("Lower packed factorization stores exact 2x2 LDL factors");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(1.0, -1.0), make_cd(3.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "zhptrf lower info");
        ASSERT_EQ_INT(1, ipiv[0], "zhptrf lower ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "zhptrf lower ipiv1");
        ASSERT_EQ_DBL(4.0, __real__ ap[0], 1.0E-12, "zhptrf lower d0 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[0], 1.0E-12, "zhptrf lower d0 imag");
        ASSERT_EQ_DBL(0.25, __real__ ap[1], 1.0E-12, "zhptrf lower l10 real");
        ASSERT_EQ_DBL(-0.25, __imag__ ap[1], 1.0E-12, "zhptrf lower l10 imag");
        ASSERT_EQ_DBL(2.5, __real__ ap[2], 1.0E-12, "zhptrf lower d1 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[2], 1.0E-12, "zhptrf lower d1 imag");
    }

    TEST_CASE("Upper packed factorization stores exact 2x2 UDUH factors");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(1.0, 1.0), make_cd(3.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "zhptrf upper info");
        ASSERT_EQ_INT(1, ipiv[0], "zhptrf upper ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "zhptrf upper ipiv1");
        ASSERT_EQ_DBL(10.0 / 3.0, __real__ ap[0], 1.0E-12, "zhptrf upper d0 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[0], 1.0E-12, "zhptrf upper d0 imag");
        ASSERT_EQ_DBL(1.0 / 3.0, __real__ ap[1], 1.0E-12, "zhptrf upper u01 real");
        ASSERT_EQ_DBL(1.0 / 3.0, __imag__ ap[1], 1.0E-12, "zhptrf upper u01 imag");
        ASSERT_EQ_DBL(3.0, __real__ ap[2], 1.0E-12, "zhptrf upper d1 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[2], 1.0E-12, "zhptrf upper d1 imag");
    }
}

int main(void) {
    srand(42);
    test_zhptrf_basic();
    print_test_summary("zhptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
