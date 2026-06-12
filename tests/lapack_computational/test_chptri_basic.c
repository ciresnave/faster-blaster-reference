#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chptri_basic(void) {
    TEST_SUITE("chptri_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(-1, info, "chptri invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(-2, info, "chptri negative n");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "chptri n=0 info");
    }

    TEST_CASE("Zero diagonal reports singular packed factorization");
    {
        char uplo = 'U';
        int n = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, 0.25F), make_cf(0.0F, 0.0F)};
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(2, info, "chptri singular diagonal info");
    }

    TEST_CASE("Upper packed inverse matches the exact 2x2 Hermitian inverse");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        int factor_info = -1;
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, 0.25F), make_cf(2.5F, 0.0F)};
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "chptrf upper factor info");
        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "chptri upper info");
        ASSERT_EQ_FLT(0.25316456F, __real__ ap[0], 1.0E-5F, "chptri upper inv00 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[0], 1.0E-5F, "chptri upper inv00 imag");
        ASSERT_EQ_FLT(-0.02531646F, __real__ ap[1], 1.0E-5F, "chptri upper inv01 real");
        ASSERT_EQ_FLT(-0.02531646F, __imag__ ap[1], 1.0E-5F, "chptri upper inv01 imag");
        ASSERT_EQ_FLT(0.40506330F, __real__ ap[2], 1.0E-5F, "chptri upper inv11 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[2], 1.0E-5F, "chptri upper inv11 imag");
    }

    TEST_CASE("Lower packed inverse writes the exact 2x2 Hermitian inverse into lower slots");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        int factor_info = -1;
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, -0.25F), make_cf(2.5F, 0.0F)};
        float _Complex work[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        chptrf_(&uplo, &n, ap, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "chptrf lower factor info");
        chptri_(&uplo, &n, ap, ipiv, work, &info);
        ASSERT_EQ_INT(0, info, "chptri lower info");
        ASSERT_EQ_FLT(0.25316456F, __real__ ap[0], 1.0E-5F, "chptri lower inv00 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[0], 1.0E-5F, "chptri lower inv00 imag");
        ASSERT_EQ_FLT(-0.02531646F, __real__ ap[1], 1.0E-5F, "chptri lower inv10 real");
        ASSERT_EQ_FLT(0.02531646F, __imag__ ap[1], 1.0E-5F, "chptri lower inv10 imag");
        ASSERT_EQ_FLT(0.40506330F, __real__ ap[2], 1.0E-5F, "chptri lower inv11 real");
        ASSERT_EQ_FLT(0.0F, __imag__ ap[2], 1.0E-5F, "chptri lower inv11 imag");
    }
}

int main(void) {
    srand(42);
    test_chptri_basic();
    print_test_summary("chptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
