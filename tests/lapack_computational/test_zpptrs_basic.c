/* Test for zpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpptrs_basic(void) {
    TEST_SUITE("zpptrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(1.0, -2.0)};
        double _Complex b[1] = {make_zc(3.0, 4.0)};
        int ldb = 1;
        int info = -123;
        const double _Complex expected_ap[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_b[1] = {make_zc(3.0, 4.0)};
        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "zpptrs_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, expected_ap, 1, 0.0), "zpptrs_ preserves AP");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 1, 0.0), "zpptrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "zpptrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "zpptrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "zpptrs negative nrhs info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(1.0, 0.5), make_zc(3.0, 0.0)};
        double _Complex b[2] = {make_zc(8.0, 4.0), make_zc(21.0, -3.0)};
        int ldb = 1;
        int info = 0;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "zpptrs short ldb info");
    }

    TEST_CASE("1x1 upper-factor solve returns expected solution");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = -1;
        double _Complex expected = make_zc(2.0, 1.0);

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpptrs solve info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, &expected, 1, 1.0E-12), "zpptrs solution");
    }

    TEST_CASE("2x2 lower packed solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(1.0, 1.0), make_zc(2.0, 0.0)};
        double _Complex b[4] = {
            make_zc(8.0, -4.0),
            make_zc(14.0, 2.0),
            make_zc(2.0, -2.0),
            make_zc(6.0, 0.0)
        };
        const double _Complex expected[4] = {
            make_zc(1.0, 0.0),
            make_zc(2.0, 0.0),
            make_zc(0.0, 0.0),
            make_zc(1.0, 0.0)
        };
        int ldb = 2;
        int info = -1;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpptrs lower 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 4, 1.0E-12), "zpptrs lower rhs solutions");
    }

    TEST_CASE("2x2 upper packed solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(1.0, -1.0), make_zc(2.0, 0.0)};
        double _Complex b[4] = {
            make_zc(8.0, -4.0),
            make_zc(14.0, 2.0),
            make_zc(2.0, -2.0),
            make_zc(6.0, 0.0)
        };
        const double _Complex expected[4] = {
            make_zc(1.0, 0.0),
            make_zc(2.0, 0.0),
            make_zc(0.0, 0.0),
            make_zc(1.0, 0.0)
        };
        int ldb = 2;
        int info = -1;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpptrs upper 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 4, 1.0E-12), "zpptrs upper rhs solutions");
    }

    TEST_CASE("lower packed solve reports zero second diagonal before solving");
    {
        char uplo = 'L';
        int n = 3;
        int nrhs = 1;
        double _Complex ap[6] = {
            make_zc(2.0, 0.0),
            make_zc(1.0, 0.5),
            make_zc(-0.5, 0.25),
            make_zc(0.0, 0.0),
            make_zc(0.25, -0.75),
            make_zc(3.0, 0.0)
        };
        double _Complex b[3] = {make_zc(7.0, 1.0), make_zc(8.0, -2.0), make_zc(9.0, 3.0)};
        const double _Complex expected_b[3] = {make_zc(7.0, 1.0), make_zc(8.0, -2.0), make_zc(9.0, 3.0)};
        int ldb = 3;
        int info = -1;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "zpptrs lower singular info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 3, 0.0), "zpptrs lower singular preserves rhs");
    }

    TEST_CASE("upper packed solve reports zero second diagonal before solving");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        double _Complex ap[6] = {
            make_zc(2.0, 0.0),
            make_zc(1.0, -0.5),
            make_zc(0.0, 0.0),
            make_zc(-0.5, 0.25),
            make_zc(0.25, 0.75),
            make_zc(3.0, 0.0)
        };
        double _Complex b[3] = {make_zc(7.0, 1.0), make_zc(8.0, -2.0), make_zc(9.0, 3.0)};
        const double _Complex expected_b[3] = {make_zc(7.0, 1.0), make_zc(8.0, -2.0), make_zc(9.0, 3.0)};
        int ldb = 3;
        int info = -1;

        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "zpptrs upper singular info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 3, 0.0), "zpptrs upper singular preserves rhs");
    }
}

int main(void) {
    srand(42);
    test_zpptrs_basic();
    print_test_summary("zpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
