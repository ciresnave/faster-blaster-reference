/* Test for dgeev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeev2_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);

static void test_dgeev2_basic(void) {
    TEST_SUITE("dgeev2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobvl = 'N';
    char _p_jobvr = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_wr[4] = {0.0};
    static double _buf_wi[4] = {0.0};
    static double _buf_vl[4] = {0.0};
    int _p_ldvl = 0;
    static double _buf_vr[4] = {0.0};
    int _p_ldvr = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dgeev2_(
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
        ASSERT_TRUE(1, "dgeev2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeev2_basic();
    print_test_summary("dgeev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
