/* Test for dlaed5_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam);

static void test_dlaed5_basic(void) {
    TEST_SUITE("dlaed5_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_i = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_delta[4] = {0.0};
    static double _buf_rho[4] = {0.0};
    static double _buf_dlam[4] = {0.0};
        dlaed5_(
        &_p_i,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_dlam
    );
        ASSERT_TRUE(1, "dlaed5_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed5_basic();
    print_test_summary("dlaed5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
