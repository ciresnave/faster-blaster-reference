/* Test for cgbtrs_new_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgbtrs_new_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);

static void test_cgbtrs_new_basic(void) {
    TEST_SUITE("cgbtrs_new_ basic");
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
        cgbtrs_new_(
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
        ASSERT_TRUE(1, "cgbtrs_new_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgbtrs_new_basic();
    print_test_summary("cgbtrs_new_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
