/* Test for zpotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpotri_basic(void) {
    TEST_SUITE("zpotri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double _Complex a[1] = {make_zc(1.0, -2.0)};
        int lda = 1;
        int info = -123;
        const double _Complex expected_a[1] = {make_zc(1.0, -2.0)};
        zpotri_(&uplo, &n, a, &lda, &info);
        ASSERT_TRUE(info == 0, "zpotri_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected_a, 1, 0.0), "zpotri_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double _Complex a[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "zpotri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double _Complex a[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-2, info, "zpotri negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex a[4] = {make_zc(2.0, 0.0), make_zc(0.0, 0.0), make_zc(1.0, 0.5), make_zc(3.0, 0.0)};
        int lda = 1;
        int info = 0;

        zpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-4, info, "zpotri short lda info");
    }

    TEST_CASE("singular factor reports first zero diagonal");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {make_zc(0.0, 0.0)};
        int lda = 1;
        int info = 0;
        double _Complex expected[1] = {make_zc(0.0, 0.0)};

        zpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(1, info, "zpotri singular factor info");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected, 1, 0.0), "zpotri singular factor preserved entry");
    }

    TEST_CASE("1x1 upper-factor inverse returns expected result");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        int info = -1;
        double _Complex expected[1] = {make_zc(0.25, 0.0)};

        zpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "zpotri inverse info");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected, 1, 1.0E-12), "zpotri inverse value");
    }
}

int main(void) {
    srand(42);
    test_zpotri_basic();
    print_test_summary("zpotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
