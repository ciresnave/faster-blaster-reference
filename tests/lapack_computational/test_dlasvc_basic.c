/* Test for dlasvc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasvc_(double *d, int *n, double *q, double *u, double *v, double *info_ptr);

static void test_dlasvc_basic(void) {
    TEST_SUITE("dlasvc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_d[4] = {0.0};
    int _p_n = 0;
    static double _buf_q[4] = {0.0};
    static double _buf_u[4] = {0.0};
    static double _buf_v[4] = {0.0};
    static double _buf_info_ptr[4] = {0.0};
        dlasvc_(
        _buf_d,
        &_p_n,
        _buf_q,
        _buf_u,
        _buf_v,
        _buf_info_ptr
    );
        ASSERT_TRUE(1, "dlasvc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasvc_basic();
    print_test_summary("dlasvc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
