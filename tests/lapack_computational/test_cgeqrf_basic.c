/* Deterministic tests for cgeqrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cgeqrf_basic(void) {
    TEST_SUITE("cgeqrf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cgeqrf_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "cgeqrf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "cgeqrf_ rejects lda < m");
    }

    TEST_CASE("Rejects insufficient lwork");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        float _Complex a[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex tau[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -7, "cgeqrf_ rejects short workspace");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        float _Complex a[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex tau[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgeqrf_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cgeqrf_ workspace query returns positive size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
    int m = 0;
    int n = 0;
    float _Complex a[1] = {make_cf(1.0F, -2.0F)};
    int lda = 1;
    float _Complex tau[1] = {make_cf(-3.0F, 4.0F)};
    float _Complex work[1] = {make_cf(5.0F, -6.0F)};
    int lwork = 1;
    int info = -123;
    const float _Complex expected_a[1] = {make_cf(1.0F, -2.0F)};
    const float _Complex expected_tau[1] = {make_cf(-3.0F, 4.0F)};
    const float _Complex expected_work[1] = {make_cf(5.0F, -6.0F)};
    cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "cgeqrf_ info for m=0");
    ASSERT_TRUE(compare_complex_float_array_ieee(a, expected_a, 1, 0.0F), "cgeqrf_ preserves A");
    ASSERT_TRUE(compare_complex_float_array_ieee(tau, expected_tau, 1, 0.0F), "cgeqrf_ preserves tau");
    ASSERT_TRUE(compare_complex_float_array_ieee(work, expected_work, 1, 0.0F), "cgeqrf_ preserves work");
    }

    TEST_CASE("Single column stores deterministic reflector");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        float _Complex a[2] = {make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(0.0F, 0.0F)};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};

        cgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgeqrf_ accepts a simple 2x1 column");
        ASSERT_EQ_FLT(crealf(a[0]), -1.0F, 1.0e-6F, "cgeqrf_ stores transformed diagonal real part");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cgeqrf_ stores transformed diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0F, 1.0e-6F, "cgeqrf_ stores reflector tail real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.0F, 1.0e-6F, "cgeqrf_ stores reflector tail imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.0F, 1.0e-6F, "cgeqrf_ returns reflector scalar real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "cgeqrf_ returns reflector scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgeqrf_basic();
    print_test_summary("cgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
