/* Test for zpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpttrs_basic(void) {
    TEST_SUITE("zpttrs_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        double d[1] = {NAN};
        double _Complex e[1] = {make_zc(1.0, -2.0)};
        double _Complex b[1] = {make_zc(3.0, 4.0)};
        int ldb = 1;
        int info = -123;
        const double expected_d[1] = {NAN};
        const double _Complex expected_e[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_b[1] = {make_zc(3.0, 4.0)};

        zpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpttrs n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "zpttrs preserves d");
        ASSERT_TRUE(compare_complex_double_array_ieee(e, expected_e, 1, 0.0), "zpttrs preserves e");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 1, 0.0), "zpttrs preserves B");
    }

    TEST_CASE("1x1 solve scales rhs by diagonal");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {make_zc(1.0, -2.0)};
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = -123;
        const double _Complex expected_e[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_b[1] = {make_zc(2.0, 1.0)};

        zpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpttrs 1x1 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 1, 1.0E-12), "zpttrs 1x1 solution");
        ASSERT_TRUE(compare_complex_double_array_ieee(e, expected_e, 1, 0.0), "zpttrs 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 lower-stored factorization solves a coupled Hermitian system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_zc(1.0, 1.0)};
        double _Complex b[2] = {make_zc(5.0, 1.0), make_zc(10.0, -3.0)};
        int ldb = 2;
        int info = -123;

        zpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "zpttrs lower factorization info");

        info = -123;
        zpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpttrs lower solve info");
        ASSERT_EQ_DBL(__real__(b[0]), 1.0, 1.0E-12, "zpttrs lower x[0].real");
        ASSERT_EQ_DBL(__imag__(b[0]), 1.0, 1.0E-12, "zpttrs lower x[0].imag");
        ASSERT_EQ_DBL(__real__(b[1]), 2.0, 1.0E-12, "zpttrs lower x[1].real");
        ASSERT_EQ_DBL(__imag__(b[1]), -1.0, 1.0E-12, "zpttrs lower x[1].imag");
    }

    TEST_CASE("2x2 upper-stored factorization solves the same Hermitian system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_zc(1.0, -1.0)};
        double _Complex b[2] = {make_zc(5.0, 1.0), make_zc(10.0, -3.0)};
        int ldb = 2;
        int info = -123;

        zpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "zpttrs upper factorization info");

        info = -123;
        zpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpttrs upper solve info");
        ASSERT_EQ_DBL(__real__(b[0]), 1.0, 1.0E-12, "zpttrs upper x[0].real");
        ASSERT_EQ_DBL(__imag__(b[0]), 1.0, 1.0E-12, "zpttrs upper x[0].imag");
        ASSERT_EQ_DBL(__real__(b[1]), 2.0, 1.0E-12, "zpttrs upper x[1].real");
        ASSERT_EQ_DBL(__imag__(b[1]), -1.0, 1.0E-12, "zpttrs upper x[1].imag");
    }
}

int main(void) {
    srand(42);
    test_zpttrs_basic();
    print_test_summary("zpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
