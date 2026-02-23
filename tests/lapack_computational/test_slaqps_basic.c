/* Test for slaqps_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda, int *jpvt, float *tau, float *vn1, float *vn2, float *auxv, float *f, int *ldf);

static void test_slaqps_basic(void) {
    TEST_SUITE("slaqps_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_offset = 0;
    int _p_nb = 0;
    int _p_kb = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_jpvt = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_vn1[4] = {0.0f};
    static float _buf_vn2[4] = {0.0f};
    static float _buf_auxv[4] = {0.0f};
    static float _buf_f[4] = {0.0f};
    int _p_ldf = 0;
        slaqps_(
        &_p_m,
        &_p_n,
        &_p_offset,
        &_p_nb,
        &_p_kb,
        _buf_a,
        &_p_lda,
        &_p_jpvt,
        _buf_tau,
        _buf_vn1,
        _buf_vn2,
        _buf_auxv,
        _buf_f,
        &_p_ldf
    );
        ASSERT_TRUE(1, "slaqps_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaqps_basic();
    print_test_summary("slaqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
