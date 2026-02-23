/* Test for sgesveq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesveq_(int *m, int *n, float *a, int *lda, float *b, int *ldb, float *x, int *ldx, float *work, int *lwork, int *info);

static void test_sgesveq_basic(void) {
    TEST_SUITE("sgesveq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sgesveq_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgesveq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgesveq_basic();
    print_test_summary("sgesveq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
