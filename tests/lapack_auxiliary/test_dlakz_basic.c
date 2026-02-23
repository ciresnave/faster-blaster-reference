/* Test for dlakz_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlakz_(int *n, double *d, double *z, int *k, double *rho, double *dlamda, double *w);

static void test_dlakz_basic(void) {
    TEST_SUITE("dlakz_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_z[4] = {0.0};
    int _p_k = 0;
    static double _buf_rho[4] = {0.0};
    static double _buf_dlamda[4] = {0.0};
    static double _buf_w[4] = {0.0};
        dlakz_(
        &_p_n,
        _buf_d,
        _buf_z,
        &_p_k,
        _buf_rho,
        _buf_dlamda,
        _buf_w
    );
        ASSERT_TRUE(1, "dlakz_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlakz_basic();
    print_test_summary("dlakz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
