/* Test for zpotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpotrf_basic(void) {
    TEST_SUITE("zpotrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double _Complex A[1] = {make_zc(1.0, -2.0)};
        int lda = 1;
        int info = -123;
        const double _Complex expected_A[1] = {make_zc(1.0, -2.0)};
        zpotrf_(&uplo, &n, A, &lda, &info);
        ASSERT_TRUE(info == 0, "zpotrf_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(A, expected_A, 1, 0.0), "zpotrf_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double _Complex A[1] = {make_zc(4.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-1, info, "zpotrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double _Complex A[1] = {make_zc(4.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-2, info, "zpotrf negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex A[4] = {make_zc(4.0, 0.0), make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(3.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-4, info, "zpotrf short lda info");
    }

    TEST_CASE("non positive definite matrix reports pivot");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex A[1] = {make_zc(0.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(1, info, "zpotrf non positive definite info");
    }

    TEST_CASE("1x1 upper factorization returns square root");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex A[1] = {make_zc(4.0, 0.0)};
        int lda = 1;
        int info = -1;
        double _Complex expected = make_zc(2.0, 0.0);

        zpotrf_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "zpotrf factorization info");
        ASSERT_TRUE(compare_complex_double_array_ieee(A, &expected, 1, 1.0E-12), "zpotrf diagonal factor");
    }
}

int main(void) {
    srand(42);
    test_zpotrf_basic();
    print_test_summary("zpotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
