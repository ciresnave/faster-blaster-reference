/* Test for dlasd4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasd4_(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work, int *info);

static void test_dlasd4_basic(void) {
    TEST_SUITE("dlasd4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_delta[4] = {0.0};
    static double _buf_rho[4] = {0.0};
    static double _buf_sigma[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlasd4_(
        &_p_n,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_sigma,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasd4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasd4_basic();
    print_test_summary("dlasd4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
