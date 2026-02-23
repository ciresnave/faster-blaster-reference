/* Test for dlakp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlakp_(int *n, double *d, double *e, int *k, double *z, double *w, double *lambd, double *relerr);

static void test_dlakp_basic(void) {
    TEST_SUITE("dlakp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    int _p_k = 0;
    static double _buf_z[4] = {0.0};
    static double _buf_w[4] = {0.0};
    static double _buf_lambd[4] = {0.0};
    static double _buf_relerr[4] = {0.0};
        dlakp_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_k,
        _buf_z,
        _buf_w,
        _buf_lambd,
        _buf_relerr
    );
        ASSERT_TRUE(1, "dlakp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlakp_basic();
    print_test_summary("dlakp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
