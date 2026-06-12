/* Test for zpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpotrs_basic(void) {
    TEST_SUITE("zpotrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        double _Complex A[1] = {make_zc(1.0, -2.0)};
        int lda = 1;
        double _Complex B[1] = {make_zc(3.0, 4.0)};
        int ldb = 1;
        int info = -123;
        const double _Complex expected_A[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_B[1] = {make_zc(3.0, 4.0)};
        zpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
        ASSERT_TRUE(info == 0, "zpotrs_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(A, expected_A, 1, 0.0), "zpotrs_ preserves A");
        ASSERT_TRUE(compare_complex_double_array_ieee(B, expected_B, 1, 0.0), "zpotrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        double _Complex A[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        double _Complex B[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "zpotrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        double _Complex A[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        double _Complex B[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "zpotrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        double _Complex A[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        double _Complex B[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "zpotrs negative nrhs info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        double _Complex A[4] = {make_zc(2.0, 0.0), make_zc(1.0, 0.5), make_zc(0.0, 0.0), make_zc(3.0, 0.0)};
        double _Complex B[2] = {make_zc(8.0, 4.0), make_zc(21.0, -3.0)};
        int info = 0;
        int lda_short = 1;
        int ldb_short = 1;
        int lda_ok = 2;

        zpotrs_(&uplo, &n, &nrhs, A, &lda_short, B, &lda_ok, &info);
        ASSERT_EQ_INT(-5, info, "zpotrs short lda info");

        info = 0;
        zpotrs_(&uplo, &n, &nrhs, A, &lda_ok, B, &ldb_short, &info);
        ASSERT_EQ_INT(-7, info, "zpotrs short ldb info");
    }

    TEST_CASE("1x1 upper-factor solve returns expected solution");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        double _Complex A[1] = {make_zc(2.0, 0.0)};
        int lda = 1;
        double _Complex B[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = -1;
        double _Complex expected = make_zc(2.0, 1.0);

        zpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpotrs solve info");
        ASSERT_TRUE(compare_complex_double_array_ieee(B, &expected, 1, 1.0E-12), "zpotrs solution");
    }
}

int main(void) {
    srand(42);
    test_zpotrs_basic();
    print_test_summary("zpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
