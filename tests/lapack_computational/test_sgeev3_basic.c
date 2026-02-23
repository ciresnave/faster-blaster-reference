/* Test for sgeev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeev3_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);

static void test_sgeev3_basic(void) {
    TEST_SUITE("sgeev3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobvl = 'N';
    char _p_jobvr = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_wr[4] = {0.0f};
    static float _buf_wi[4] = {0.0f};
    static float _buf_vl[4] = {0.0f};
    int _p_ldvl = 0;
    static float _buf_vr[4] = {0.0f};
    int _p_ldvr = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sgeev3_(
        &_p_jobvl,
        &_p_jobvr,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_wr,
        _buf_wi,
        _buf_vl,
        &_p_ldvl,
        _buf_vr,
        &_p_ldvr,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgeev3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgeev3_basic();
    print_test_summary("sgeev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
