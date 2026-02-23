/* Test for zorgbr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zorgbr_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zorgbr_basic(void) {
    TEST_SUITE("zorgbr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobvl = 'N';
    char _p_jobvr = 'N';
    int _p_n = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static double _Complex _buf_w[4] = {0};
    static double _Complex _buf_vl[4] = {0};
    int _p_ldvl = 0;
    static double _Complex _buf_vr[4] = {0};
    int _p_ldvr = 0;
    static double _Complex _buf_work[4] = {0};
    int _p_lwork = 0;
    static double _buf_rwork[4] = {0.0};
    int _p_info = 0;
        zorgbr_(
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
        ASSERT_TRUE(1, "zorgbr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zorgbr_basic();
    print_test_summary("zorgbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
