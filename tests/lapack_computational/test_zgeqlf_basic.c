/* Deterministic tests for zgeqlf_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zgeqlf_basic(void) {
    TEST_SUITE("zgeqlf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zgeqlf_ rejects negative m");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zgeqlf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "zgeqlf_ rejects lda < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        double _Complex a[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgeqlf_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zgeqlf_ workspace query returns positive size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        double _Complex a[1] = {make_zc(1.0, -2.0)};
        int lda = 1;
        double _Complex tau[1] = {make_zc(-3.0, 4.0)};
        double _Complex work[1] = {make_zc(5.0, -6.0)};
        int lwork = 1;
        int info = -123;
        const double _Complex expected_a[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_tau[1] = {make_zc(-3.0, 4.0)};
        const double _Complex expected_work[1] = {make_zc(5.0, -6.0)};
        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zgeqlf_ info for m=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected_a, 1, 0.0), "zgeqlf_ preserves A");
        ASSERT_TRUE(compare_complex_double_array_ieee(tau, expected_tau, 1, 0.0), "zgeqlf_ preserves tau");
        ASSERT_TRUE(compare_complex_double_array_ieee(work, expected_work, 1, 0.0), "zgeqlf_ preserves work");
    }

    TEST_CASE("Single column stores deterministic reflector");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        double _Complex a[2] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgeqlf_ accepts a simple 2x1 column");
        ASSERT_EQ_DBL(creal(a[0]), 1.0, 1.0e-12, "zgeqlf_ stores reflector tail real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgeqlf_ stores reflector tail imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), -1.0, 1.0e-12, "zgeqlf_ stores transformed diagonal real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zgeqlf_ stores transformed diagonal imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 1.0, 1.0e-12, "zgeqlf_ returns reflector scalar real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgeqlf_ returns reflector scalar imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgeqlf_basic();
    print_test_summary("zgeqlf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
