/* Test for cpotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpotrf_basic(void) {
    TEST_SUITE("cpotrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float _Complex A[1] = {make_cf(1.0F, -2.0F)};
        int lda = 1;
        int info = -123;
        const float _Complex expected_A[1] = {make_cf(1.0F, -2.0F)};
        cpotrf_(&uplo, &n, A, &lda, &info);
        ASSERT_TRUE(info == 0, "cpotrf_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(A, expected_A, 1, 0.0F), "cpotrf_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float _Complex A[1] = {make_cf(4.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-1, info, "cpotrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float _Complex A[1] = {make_cf(4.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-2, info, "cpotrf negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex A[4] = {make_cf(4.0F, 0.0F), make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-4, info, "cpotrf short lda info");
    }

    TEST_CASE("non positive definite matrix reports pivot");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex A[1] = {make_cf(0.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(1, info, "cpotrf non positive definite info");
    }

    TEST_CASE("1x1 upper factorization returns square root");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex A[1] = {make_cf(4.0F, 0.0F)};
        int lda = 1;
        int info = -1;
        float _Complex expected = make_cf(2.0F, 0.0F);

        cpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "cpotrf factorization info");
        ASSERT_TRUE(compare_complex_float_array_ieee(A, &expected, 1, 1.0E-6F), "cpotrf diagonal factor");
    }
}

int main(void) {
    srand(42);
    test_cpotrf_basic();
    print_test_summary("cpotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
