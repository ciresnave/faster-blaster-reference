/* Deterministic edge-case tests for chqr2_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_chqr2_basic(void) {
    TEST_SUITE("chqr2_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "chqr2_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        chqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "chqr2_ rejects negative n");
    }

    TEST_CASE("1x1 factorization returns zero reflector");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {make_cf(3.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(-1.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "chqr2_ accepts 1x1 input");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 1.0e-6F, "chqr2_ leaves the 1x1 entry real part unchanged");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "chqr2_ leaves the 1x1 entry imaginary part unchanged");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-6F, "chqr2_ returns zero reflector real part for 1x1 input");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "chqr2_ returns zero reflector imaginary part for 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        float _Complex a[2] = {make_cf(3.0F, 0.0F), make_cf(4.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        chqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "chqr2_ accepts 2x1 input");
        ASSERT_EQ_FLT(crealf(a[0]), -5.0F, 1.0e-5F, "chqr2_ stores the reflected R entry real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "chqr2_ stores the reflected R entry imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 0.5F, 1.0e-6F, "chqr2_ stores the Householder vector real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "chqr2_ stores the Householder vector imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.6F, 1.0e-5F, "chqr2_ returns the expected Householder scalar real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "chqr2_ returns the expected Householder scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_chqr2_basic();
    print_test_summary("chqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
