/* Test for dlarub_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarub_(int *m, int *n, int *ncc, double *a, int *lda, double *tauq, double *taup, double *b, int *ldb, double *rwork);

static void test_dlarub_basic(void) {
    TEST_SUITE("dlarub_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_ncc = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tauq[4] = {0.0};
    static double _buf_taup[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_rwork[4] = {0.0};
        dlarub_(
        &_p_m,
        &_p_n,
        &_p_ncc,
        _buf_a,
        &_p_lda,
        _buf_tauq,
        _buf_taup,
        _buf_b,
        &_p_ldb,
        _buf_rwork
    );
        ASSERT_TRUE(1, "dlarub_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarub_basic();
    print_test_summary("dlarub_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
