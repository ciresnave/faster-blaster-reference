#include "../test_common.h"
#include "scalapack_reference.h"

static void test_psgeqrf_basic_factorization(void) {
    TEST_SUITE("psgeqrf basic");
    TEST_CASE("psgeqrf factors a 1x1 real matrix without introducing Householder data");

    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = -1;
    float a[1] = {4.0F};
    float tau[1] = {-1.0F};
    float work[1] = {0.0F};

    psgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "psgeqrf info");
    ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgeqrf factor");
    ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgeqrf tau");
}

int main(void) {
    reset_test_stats();
    test_psgeqrf_basic_factorization();
    print_test_summary("psgeqrf basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}