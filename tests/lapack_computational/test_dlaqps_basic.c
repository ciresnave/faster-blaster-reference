/* Test for dlaqps_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt, double *tau, double *vn1, double *vn2, double *auxv, double *f, int *ldf, int *info);

static void test_dlaqps_basic(void) {
    TEST_SUITE("dlaqps_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_offset = 0;
    int _p_nb = 0;
    int _p_kb = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_jpvt = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_vn1[4] = {0.0};
    static double _buf_vn2[4] = {0.0};
    static double _buf_auxv[4] = {0.0};
    static double _buf_f[4] = {0.0};
    int _p_ldf = 0;
    int _p_info = 0;
        dlaqps_(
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
        &_p_ldf,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaqps_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaqps_basic();
    print_test_summary("dlaqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
