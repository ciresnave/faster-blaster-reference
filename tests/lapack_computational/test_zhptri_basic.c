#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhptri_basic(void) {
    TEST_SUITE("zhptri_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex work[1] = {make_cd(0.0, 0.0)};

        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(-1, info, "zhptri invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex work[1] = {make_cd(0.0, 0.0)};

        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(-2, info, "zhptri negative n");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(0.0, 0.0)};
        double _Complex work[1] = {make_cd(0.0, 0.0)};

        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "zhptri n=0 info");
    }

    TEST_CASE("Zero diagonal reports singular packed factorization");
    {
        char uplo = 'U';
        int n = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, 0.25), make_cd(0.0, 0.0)};
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};

        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(2, info, "zhptri singular diagonal info");
    }

    TEST_CASE("Upper packed inverse matches the exact 2x2 Hermitian inverse");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        int factor_info = -1;
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, 0.25), make_cd(2.5, 0.0)};
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "zhptrf upper factor info");
        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "zhptri upper info");
        ASSERT_EQ_DBL(0.2531645569620253, __real__ ap[0], 1.0E-12, "zhptri upper inv00 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[0], 1.0E-12, "zhptri upper inv00 imag");
        ASSERT_EQ_DBL(-0.02531645569620253, __real__ ap[1], 1.0E-12, "zhptri upper inv01 real");
        ASSERT_EQ_DBL(-0.02531645569620253, __imag__ ap[1], 1.0E-12, "zhptri upper inv01 imag");
        ASSERT_EQ_DBL(0.4050632911392405, __real__ ap[2], 1.0E-12, "zhptri upper inv11 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[2], 1.0E-12, "zhptri upper inv11 imag");
    }

    TEST_CASE("Lower packed inverse writes the exact 2x2 Hermitian inverse into lower slots");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        int factor_info = -1;
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(2.5, 0.0)};
        double _Complex work[2] = {make_cd(0.0, 0.0), make_cd(0.0, 0.0)};

        zhptrf_(&uplo, &n, ap, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "zhptrf lower factor info");
        zhptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "zhptri lower info");
        ASSERT_EQ_DBL(0.2531645569620253, __real__ ap[0], 1.0E-12, "zhptri lower inv00 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[0], 1.0E-12, "zhptri lower inv00 imag");
        ASSERT_EQ_DBL(-0.02531645569620253, __real__ ap[1], 1.0E-12, "zhptri lower inv10 real");
        ASSERT_EQ_DBL(0.02531645569620253, __imag__ ap[1], 1.0E-12, "zhptri lower inv10 imag");
        ASSERT_EQ_DBL(0.4050632911392405, __real__ ap[2], 1.0E-12, "zhptri lower inv11 real");
        ASSERT_EQ_DBL(0.0, __imag__ ap[2], 1.0E-12, "zhptri lower inv11 imag");
    }
}

int main(void) {
    srand(42);
    test_zhptri_basic();
    print_test_summary("zhptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
