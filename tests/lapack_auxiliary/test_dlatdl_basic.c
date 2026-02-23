/* Test for dlatdl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlatdl_(int *n, double *a, double *b, double *c, double *d, double *e, double *f, int *info);

static void test_dlatdl_basic(void) {
    TEST_SUITE("dlatdl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_f[4] = {0.0};
    int _p_info = 0;
        dlatdl_(
        &_p_n,
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_d,
        _buf_e,
        _buf_f,
        &_p_info
    );
        ASSERT_TRUE(1, "dlatdl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlatdl_basic();
    print_test_summary("dlatdl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
