/* Test for sstev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sstev3_(const int *n, float *d, float *e, float *w, float *z, const int *ldz, int *info);

static void test_sstev3_basic(void) {
    TEST_SUITE("sstev3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    int _p_info = 0;
        sstev3_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_w,
        _buf_z,
        &_p_ldz,
        &_p_info
    );
        ASSERT_TRUE(1, "sstev3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sstev3_basic();
    print_test_summary("sstev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
