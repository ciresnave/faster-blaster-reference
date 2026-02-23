/* Test for slatdl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slatdl_(int *n, float *a, float *b, float *c, float *d, float *e, float *f, int *info);

static void test_slatdl_basic(void) {
    TEST_SUITE("slatdl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_f[4] = {0.0f};
    int _p_info = 0;
        slatdl_(
        &_p_n,
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_d,
        _buf_e,
        _buf_f,
        &_p_info
    );
        ASSERT_TRUE(1, "slatdl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slatdl_basic();
    print_test_summary("slatdl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
