/* Additional dedicated tests for zgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex(double real, double imag) {
    return real + (imag * _Complex_I);
}

static void test_zgelqf_basic_v2(void) {
    TEST_SUITE("zgelqf_ basic v2");

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double _Complex a[1] = {make_complex(2.0, 0.0)};
        double _Complex tau[1] = {make_complex(9.0, 3.0)};
        double _Complex work[1] = {make_complex(0.0, 0.0)};
        int info = -1;

        zgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgelqf_ handles 1x1 input");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "zgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgelqf_ keeps positive scalar imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgelqf_ sets tau real part to zero");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgelqf_ sets tau imaginary part to zero");
    }

    TEST_CASE("Rejects negative m without touching inputs");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double _Complex a[1] = {make_complex(7.0, -1.0)};
        double _Complex tau[1] = {make_complex(5.0, 2.0)};
        double _Complex work[1] = {make_complex(0.0, 0.0)};
        int info = -1;

        zgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "zgelqf_ reports negative m");
        ASSERT_EQ_DBL(creal(a[0]), 7.0, 0.0, "negative m preserves matrix real part");
        ASSERT_EQ_DBL(cimag(a[0]), -1.0, 0.0, "negative m preserves matrix imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 5.0, 0.0, "negative m preserves tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 2.0, 0.0, "negative m preserves tau imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgelqf_basic_v2();
    print_test_summary("zgelqf_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
