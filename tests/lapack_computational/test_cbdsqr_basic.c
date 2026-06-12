#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cbdsqr_basic(void) {
    TEST_SUITE("cbdsqr_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        char uplo = 'X';
        int n = 1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(0.0F, 0.0F)};
        int ldc = 1;
        float rwork[1] = {0.0F};
        int info = 0;

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -1, "cbdsqr invalid UPLO info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        int n = -1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(0.0F, 0.0F)};
        int ldc = 1;
        float rwork[1] = {0.0F};
        int info = 0;

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -2, "cbdsqr negative n info");
    }

    TEST_CASE("Rejects invalid LDVT when vectors requested");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 1;
        int nru = 0;
        int ncc = 0;
        float d[2] = {1.0F, 2.0F};
        float e[1] = {0.0F};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(0.0F, 0.0F)};
        int ldc = 1;
        float rwork[2] = {0.0F, 0.0F};
        int info = 0;

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, -9, "cbdsqr invalid ldvt info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        int n = 0;
        int ncvt = 1;
        int nru = 1;
        int ncc = 1;
        float d[1] = {NAN};
        float e[1] = {-0.0F};
        float _Complex vt[1] = {make_cf(1.0F, 2.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(-3.0F, 4.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(5.0F, -6.0F)};
        int ldc = 1;
        float rwork[1] = {INFINITY};
        int info = -123;
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {-0.0F};
        const float _Complex expected_vt[1] = {make_cf(1.0F, 2.0F)};
        const float _Complex expected_u[1] = {make_cf(-3.0F, 4.0F)};
        const float _Complex expected_c[1] = {make_cf(5.0F, -6.0F)};
        const float expected_rwork[1] = {INFINITY};

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_TRUE(info == 0, "cbdsqr_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "cbdsqr_ preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "cbdsqr_ preserves e");
        ASSERT_TRUE(compare_complex_float_array_ieee(vt, expected_vt, 1, 0.0F), "cbdsqr_ preserves VT");
        ASSERT_TRUE(compare_complex_float_array_ieee(u, expected_u, 1, 0.0F), "cbdsqr_ preserves U");
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected_c, 1, 0.0F), "cbdsqr_ preserves C");
        ASSERT_TRUE(compare_float_array_ieee(rwork, expected_rwork, 1, 0.0F), "cbdsqr_ preserves rwork");
    }

    TEST_CASE("1x1 normalizes sign and initializes requested vectors");
    {
        char uplo = 'L';
        int n = 1;
        int ncvt = 1;
        int nru = 1;
        int ncc = 0;
        float d[1] = {-3.0F};
        float e[1] = {7.0F};
        float _Complex vt[1] = {make_cf(-9.0F, 8.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(4.0F, -5.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(2.0F, 1.0F)};
        int ldc = 1;
        float rwork[1] = {0.0F};
        int info = -1;

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, 0, "cbdsqr 1x1 info");
        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "cbdsqr 1x1 singular value");
        ASSERT_TRUE(compare_complex_float_array_ieee(vt, (const float _Complex[]){make_cf(1.0F, 0.0F)}, 1, 0.0F),
                    "cbdsqr 1x1 VT identity");
        ASSERT_TRUE(compare_complex_float_array_ieee(u, (const float _Complex[]){make_cf(1.0F, 0.0F)}, 1, 0.0F),
                    "cbdsqr 1x1 U identity");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "cbdsqr 1x1 preserves e");
    }

    TEST_CASE("Diagonal 2x2 returns sorted nonnegative singular values");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[2] = {-3.0F, 1.0F};
        float e[1] = {0.0F};
        float _Complex vt[1] = {make_cf(0.0F, 0.0F)};
        int ldvt = 1;
        float _Complex u[1] = {make_cf(0.0F, 0.0F)};
        int ldu = 1;
        float _Complex c[1] = {make_cf(0.0F, 0.0F)};
        int ldc = 1;
        float rwork[2] = {0.0F, 0.0F};
        int info = -1;

        cbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, rwork, &info);
        ASSERT_EQ_INT(info, 0, "cbdsqr 2x2 info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "cbdsqr smallest singular value");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "cbdsqr largest singular value");
    }
}

int main(void) {
    srand(42);
    test_cbdsqr_basic();
    print_test_summary("cbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
