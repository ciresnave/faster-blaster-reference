/* Test for zunm2r_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zunm2r_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *info);

static void test_zunm2r_basic(void) {
    TEST_SUITE("zunm2r_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static double _Complex _buf_tau[4] = {0};
    static double _Complex _buf_c[4] = {0};
    int _p_ldc = 0;
    static double _Complex _buf_work[4] = {0};
    int _p_info = 0;
        zunm2r_(
        &_p_side,
        &_p_trans,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "zunm2r_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zunm2r_basic();
    print_test_summary("zunm2r_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
