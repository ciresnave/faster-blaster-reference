/* Deterministic tests for zhqr_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zhqr_basic(void) {
    TEST_SUITE("zhqr_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int ldh = 1;
        int info = 0;
        double _Complex h[1] = {make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};

        zhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -1, "zhqr_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        zhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -2, "zhqr_ rejects negative n");
    }

    TEST_CASE("1x1 factorization stores complex reflector form");
    {
        int m = 1;
        int n = 1;
        int ldh = 1;
        int info = -1;
        double _Complex h[1] = {make_zc(3.0, 0.0)};
        double _Complex tau[1] = {make_zc(-1.0, 0.0)};

        zhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "zhqr_ accepts 1x1 input");
        ASSERT_EQ_DBL(creal(h[0]), -3.0, 1.0e-12, "zhqr_ stores the reflected 1x1 diagonal real part");
        ASSERT_EQ_DBL(cimag(h[0]), 0.0, 1.0e-12, "zhqr_ stores the reflected 1x1 diagonal imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 2.0, 1.0e-12, "zhqr_ returns the 1x1 reflector scalar real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zhqr_ returns the 1x1 reflector scalar imaginary part");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int ldh = 2;
        int info = -1;
        double _Complex h[2] = {make_zc(3.0, 0.0), make_zc(4.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};

        zhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "zhqr_ accepts 2x1 input");
        ASSERT_EQ_DBL(creal(h[0]), -5.0, 1.0e-12, "zhqr_ stores the reflected R entry real part");
        ASSERT_EQ_DBL(cimag(h[0]), 0.0, 1.0e-12, "zhqr_ stores the reflected R entry imaginary part");
        ASSERT_EQ_DBL(creal(h[1]), 0.5, 1.0e-12, "zhqr_ stores the Householder vector real part");
        ASSERT_EQ_DBL(cimag(h[1]), 0.0, 1.0e-12, "zhqr_ stores the Householder vector imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 1.6, 1.0e-12, "zhqr_ returns the expected Householder scalar real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zhqr_ returns the expected Householder scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zhqr_basic();
    print_test_summary("zhqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
