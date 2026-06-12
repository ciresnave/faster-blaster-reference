/* Deterministic edge-case tests for zhqr2_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zhqr2_basic(void) {
    TEST_SUITE("zhqr2_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "zhqr2_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        zhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "zhqr2_ rejects negative n");
    }

    TEST_CASE("1x1 factorization returns zero reflector");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {make_zc(3.0, 0.0)};
        double _Complex tau[1] = {make_zc(-1.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zhqr2_ accepts 1x1 input");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 1.0e-12, "zhqr2_ leaves the 1x1 entry real part unchanged");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zhqr2_ leaves the 1x1 entry imaginary part unchanged");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zhqr2_ returns zero reflector real part for 1x1 input");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zhqr2_ returns zero reflector imaginary part for 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        double _Complex a[2] = {make_zc(3.0, 0.0), make_zc(4.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zhqr2_ accepts 2x1 input");
        ASSERT_EQ_DBL(creal(a[0]), -5.0, 1.0e-12, "zhqr2_ stores the reflected R entry real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zhqr2_ stores the reflected R entry imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), 0.5, 1.0e-12, "zhqr2_ stores the Householder vector real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zhqr2_ stores the Householder vector imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 1.6, 1.0e-12, "zhqr2_ returns the expected Householder scalar real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zhqr2_ returns the expected Householder scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zhqr2_basic();
    print_test_summary("zhqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
