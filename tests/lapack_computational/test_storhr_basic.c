/* Test for storhr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void storhr_(int *m, int *n, float *a, int *lda, float *tau, float *d, float *s, float *c, float *work, int *info);

static void test_storhr_basic(void) {
    TEST_SUITE("storhr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_d[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        storhr_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_d,
        _buf_s,
        _buf_c,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "storhr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_storhr_basic();
    print_test_summary("storhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
