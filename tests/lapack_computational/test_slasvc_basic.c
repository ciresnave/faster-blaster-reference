/* Test for slasvc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasvc_(float *d, int *n, float *q, float *u, float *v, float *info_ptr);

static void test_slasvc_basic(void) {
    TEST_SUITE("slasvc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_d[4] = {0.0f};
    int _p_n = 0;
    static float _buf_q[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    static float _buf_v[4] = {0.0f};
    static float _buf_info_ptr[4] = {0.0f};
        slasvc_(
        _buf_d,
        &_p_n,
        _buf_q,
        _buf_u,
        _buf_v,
        _buf_info_ptr
    );
        ASSERT_TRUE(1, "slasvc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasvc_basic();
    print_test_summary("slasvc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
