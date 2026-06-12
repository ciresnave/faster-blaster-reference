/* Test for cpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpotrs_basic(void) {
    TEST_SUITE("cpotrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        float _Complex A[1] = {make_cf(1.0F, -2.0F)};
        int lda = 1;
        float _Complex B[1] = {make_cf(3.0F, 4.0F)};
        int ldb = 1;
        int info = -123;
        const float _Complex expected_A[1] = {make_cf(1.0F, -2.0F)};
        const float _Complex expected_B[1] = {make_cf(3.0F, 4.0F)};
        cpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
        ASSERT_TRUE(info == 0, "cpotrs_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(A, expected_A, 1, 0.0F), "cpotrs_ preserves A");
        ASSERT_TRUE(compare_complex_float_array_ieee(B, expected_B, 1, 0.0F), "cpotrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float _Complex A[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        float _Complex B[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "cpotrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        float _Complex A[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        float _Complex B[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "cpotrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        float _Complex A[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        float _Complex B[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "cpotrs negative nrhs info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float _Complex A[4] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 0.5F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        float _Complex B[2] = {make_cf(8.0F, 4.0F), make_cf(21.0F, -3.0F)};
        int info = 0;
        int lda_short = 1;
        int ldb_short = 1;
        int lda_ok = 2;

        cpotrs_(&uplo, &n, &nrhs, A, &lda_short, B, &lda_ok, &info);
        ASSERT_EQ_INT(-5, info, "cpotrs short lda info");

        info = 0;
        cpotrs_(&uplo, &n, &nrhs, A, &lda_ok, B, &ldb_short, &info);
        ASSERT_EQ_INT(-7, info, "cpotrs short ldb info");
    }

    TEST_CASE("1x1 upper-factor solve returns expected solution");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        float _Complex A[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        float _Complex B[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = -1;
        float _Complex expected = make_cf(2.0F, 1.0F);

        cpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpotrs solve info");
        ASSERT_TRUE(compare_complex_float_array_ieee(B, &expected, 1, 1.0E-6F), "cpotrs solution");
    }
}

int main(void) {
    srand(42);
    test_cpotrs_basic();
    print_test_summary("cpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
