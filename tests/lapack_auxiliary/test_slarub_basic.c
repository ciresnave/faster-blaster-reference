/* Test for slarub_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarub_(int *m, int *n, int *ncc, float *a, int *lda, float *tauq, float *taup, float *b, int *ldb, float *rwork);

static void test_slarub_basic(void) {
    TEST_SUITE("slarub_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_ncc = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tauq[4] = {0.0f};
    static float _buf_taup[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_rwork[4] = {0.0f};
        slarub_(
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
        ASSERT_TRUE(1, "slarub_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarub_basic();
    print_test_summary("slarub_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
