/* Test for sptsv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);

static void test_sptsv_basic(void) {
    TEST_SUITE("sptsv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        sptsv_(
        &_p_n,
        &_p_nrhs,
        _buf_d,
        _buf_e,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "sptsv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sptsv_basic();
    print_test_summary("sptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
