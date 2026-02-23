/* Test for dlarfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *V, int *ldv, double *T, int *ldt, double *C, int *ldc, double *work, int *ldwork);

static void test_dlarfb_basic(void) {
    TEST_SUITE("dlarfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_V[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_T[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_C[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
    int _p_ldwork = 0;
        dlarfb_(
        &_p_side,
        &_p_trans,
        &_p_direct,
        &_p_storev,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_V,
        &_p_ldv,
        _buf_T,
        &_p_ldt,
        _buf_C,
        &_p_ldc,
        _buf_work,
        &_p_ldwork
    );
        ASSERT_TRUE(1, "dlarfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarfb_basic();
    print_test_summary("dlarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
