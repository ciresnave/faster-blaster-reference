#include "../test_common.h"
#include "scalapack_reference.h"

static void test_pcgeqrf_basic_factorization(void) {
    TEST_SUITE("pcgeqrf basic");
    TEST_CASE("pcgeqrf factors a 1x1 complex matrix and produces the expected reflector");

    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = -1;
    float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
    float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
    float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

    pcgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "pcgeqrf info");
    ASSERT_EQ_FLT(crealf(a[0]), -4.0F, 1.0e-5F, "pcgeqrf factor real");
    ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgeqrf factor imag");
    ASSERT_EQ_FLT(crealf(tau[0]), 2.0F, 1.0e-5F, "pcgeqrf tau real");
    ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgeqrf tau imag");
}

int main(void) {
    reset_test_stats();
    test_pcgeqrf_basic_factorization();
    print_test_summary("pcgeqrf basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}