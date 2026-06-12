/* Deterministic tests for chqr_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_chqr_basic(void) {
    TEST_SUITE("chqr_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int ldh = 1;
        int info = 0;
        float _Complex h[1] = {make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};

        chqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -1, "chqr_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        chqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -2, "chqr_ rejects negative n");
    }

    TEST_CASE("1x1 factorization stores complex reflector form");
    {
        int m = 1;
        int n = 1;
        int ldh = 1;
        int info = -1;
        float _Complex h[1] = {make_cf(3.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(-1.0F, 0.0F)};

        chqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "chqr_ accepts 1x1 input");
        ASSERT_EQ_FLT(crealf(h[0]), -3.0F, 1.0e-6F, "chqr_ stores the reflected 1x1 diagonal real part");
        ASSERT_EQ_FLT(cimagf(h[0]), 0.0F, 1.0e-6F, "chqr_ stores the reflected 1x1 diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 2.0F, 1.0e-6F, "chqr_ returns the 1x1 reflector scalar real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "chqr_ returns the 1x1 reflector scalar imaginary part");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int ldh = 2;
        int info = -1;
        float _Complex h[2] = {make_cf(3.0F, 0.0F), make_cf(4.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};

        chqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "chqr_ accepts 2x1 input");
        ASSERT_EQ_FLT(crealf(h[0]), -5.0F, 1.0e-5F, "chqr_ stores the reflected R entry real part");
        ASSERT_EQ_FLT(cimagf(h[0]), 0.0F, 1.0e-5F, "chqr_ stores the reflected R entry imaginary part");
        ASSERT_EQ_FLT(crealf(h[1]), 0.5F, 1.0e-6F, "chqr_ stores the Householder vector real part");
        ASSERT_EQ_FLT(cimagf(h[1]), 0.0F, 1.0e-6F, "chqr_ stores the Householder vector imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.6F, 1.0e-5F, "chqr_ returns the expected Householder scalar real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "chqr_ returns the expected Householder scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_chqr_basic();
    print_test_summary("chqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
