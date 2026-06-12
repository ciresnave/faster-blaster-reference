#include "../test_common.h"
#include "scalapack_reference.h"

static void test_pdgeqrf_basic_factorization(void) {
    TEST_SUITE("pdgeqrf basic");
    TEST_CASE("pdgeqrf factors a 1x1 real matrix without introducing Householder data");

    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = -1;
    double a[1] = {4.0};
    double tau[1] = {-1.0};
    double work[1] = {0.0};

    pdgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, "pdgeqrf info");
    ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgeqrf factor");
    ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgeqrf tau");
}

int main(void) {
    reset_test_stats();
    test_pdgeqrf_basic_factorization();
    print_test_summary("pdgeqrf basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}