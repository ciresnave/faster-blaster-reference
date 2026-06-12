#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zbdsqr_basic(void) {
    TEST_SUITE("zbdsqr_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        char uplo = 'X';
        int n = 1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double _Complex vt[1] = {make_zc(0.0, 0.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(0.0, 0.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(0.0, 0.0)};
        int ldc = 1;
        double rwork[1] = {0.0};
        int info = 0;

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -1, "zbdsqr invalid UPLO info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        int n = -1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex vt[1] = {make_zc(0.0, 0.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(0.0, 0.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(0.0, 0.0)};
        int ldc = 1;
        double rwork[1] = {0.0};
        int info = 0;

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -2, "zbdsqr negative n info");
    }

    TEST_CASE("Rejects invalid LDVT when vectors requested");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 1;
        int nru = 0;
        int ncc = 0;
        double d[2] = {1.0, 2.0};
        double e[1] = {0.0};
        double _Complex vt[1] = {make_zc(0.0, 0.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(0.0, 0.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(0.0, 0.0)};
        int ldc = 1;
        double rwork[2] = {0.0, 0.0};
        int info = 0;

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -9, "zbdsqr invalid ldvt info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        int n = 0;
        int ncvt = 1;
        int nru = 1;
        int ncc = 1;
        double d[1] = {NAN};
        double e[1] = {-0.0};
        double _Complex vt[1] = {make_zc(1.0, 2.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(-3.0, 4.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(5.0, -6.0)};
        int ldc = 1;
        double rwork[1] = {INFINITY};
        int info = -123;
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {-0.0};
        const double _Complex expected_vt[1] = {make_zc(1.0, 2.0)};
        const double _Complex expected_u[1] = {make_zc(-3.0, 4.0)};
        const double _Complex expected_c[1] = {make_zc(5.0, -6.0)};
        const double expected_rwork[1] = {INFINITY};

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_TRUE(info == 0, "zbdsqr_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "zbdsqr_ preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "zbdsqr_ preserves e");
        ASSERT_TRUE(compare_complex_double_array_ieee(vt, expected_vt, 1, 0.0), "zbdsqr_ preserves VT");
        ASSERT_TRUE(compare_complex_double_array_ieee(u, expected_u, 1, 0.0), "zbdsqr_ preserves U");
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected_c, 1, 0.0), "zbdsqr_ preserves C");
        ASSERT_TRUE(compare_double_array_ieee(rwork, expected_rwork, 1, 0.0), "zbdsqr_ preserves rwork");
    }

    TEST_CASE("1x1 normalizes sign and initializes requested vectors");
    {
        char uplo = 'L';
        int n = 1;
        int ncvt = 1;
        int nru = 1;
        int ncc = 0;
        double d[1] = {-3.0};
        double e[1] = {7.0};
        double _Complex vt[1] = {make_zc(-9.0, 8.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(4.0, -5.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(2.0, 1.0)};
        int ldc = 1;
        double rwork[1] = {0.0};
        int info = -1;

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zbdsqr 1x1 info");
        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "zbdsqr 1x1 singular value");
        ASSERT_TRUE(compare_complex_double_array_ieee(vt, (const double _Complex[]){make_zc(1.0, 0.0)}, 1, 0.0),
                    "zbdsqr 1x1 VT identity");
        ASSERT_TRUE(compare_complex_double_array_ieee(u, (const double _Complex[]){make_zc(1.0, 0.0)}, 1, 0.0),
                    "zbdsqr 1x1 U identity");
        ASSERT_EQ_DBL(e[0], 7.0, 0.0, "zbdsqr 1x1 preserves e");
    }

    TEST_CASE("Diagonal 2x2 returns sorted nonnegative singular values");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[2] = {-3.0, 1.0};
        double e[1] = {0.0};
        double _Complex vt[1] = {make_zc(0.0, 0.0)};
        int ldvt = 1;
        double _Complex u[1] = {make_zc(0.0, 0.0)};
        int ldu = 1;
        double _Complex c[1] = {make_zc(0.0, 0.0)};
        int ldc = 1;
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        zbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zbdsqr 2x2 info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zbdsqr smallest singular value");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zbdsqr largest singular value");
    }
}

int main(void) {
    srand(42);
    test_zbdsqr_basic();
    print_test_summary("zbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
