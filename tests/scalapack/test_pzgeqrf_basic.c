#include "../test_common.h"
#include "scalapack_reference.h"

static void test_pzgeqrf_basic_factorization(void) {
    TEST_SUITE("pzgeqrf basic");
    TEST_CASE("pzgeqrf factors a 1x1 complex matrix and produces the expected reflector");

    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = -1;
    double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
    double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
    double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

    pzgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "pzgeqrf info");
    ASSERT_EQ_DBL(creal(a[0]), -4.0, 1.0e-12, "pzgeqrf factor real");
    ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgeqrf factor imag");
    ASSERT_EQ_DBL(creal(tau[0]), 2.0, 1.0e-12, "pzgeqrf tau real");
    ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgeqrf tau imag");
}

int main(void) {
    reset_test_stats();
    test_pzgeqrf_basic_factorization();
    print_test_summary("pzgeqrf basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}