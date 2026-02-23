/* Test for dlaed4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *f, double *info_ptr);

static void test_dlaed4_basic(void) {
    TEST_SUITE("dlaed4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_i = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_delta[4] = {0.0};
    static double _buf_rho[4] = {0.0};
    static double _buf_f[4] = {0.0};
    static double _buf_info_ptr[4] = {0.0};
        dlaed4_(
        &_p_n,
        &_p_i,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_f,
        _buf_info_ptr
    );
        ASSERT_TRUE(1, "dlaed4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed4_basic();
    print_test_summary("dlaed4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
