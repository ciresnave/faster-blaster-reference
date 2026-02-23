/* Test for cstev_order_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cstev_order_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);

static void test_cstev_order_basic(void) {
    TEST_SUITE("cstev_order_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobvl = 'N';
    char _p_jobvr = 'N';
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _Complex _buf_w[4] = {0};
    static float _Complex _buf_vl[4] = {0};
    int _p_ldvl = 0;
    static float _Complex _buf_vr[4] = {0};
    int _p_ldvr = 0;
    static float _Complex _buf_work[4] = {0};
    int _p_lwork = 0;
    static float _buf_rwork[4] = {0.0f};
    int _p_info = 0;
        cstev_order_(
        &_p_jobvl,
        &_p_jobvr,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_w,
        _buf_vl,
        &_p_ldvl,
        _buf_vr,
        &_p_ldvr,
        _buf_work,
        &_p_lwork,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "cstev_order_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cstev_order_basic();
    print_test_summary("cstev_order_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
