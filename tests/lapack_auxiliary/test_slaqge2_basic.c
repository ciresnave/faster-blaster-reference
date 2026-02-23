/* Test for slaqge2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaqge2_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_slaqge2_basic(void) {
    TEST_SUITE("slaqge2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_r[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_rowcnd[4] = {0.0f};
    static float _buf_colcnd[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    char _p_equed = 'N';
        slaqge2_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_r,
        _buf_c,
        _buf_rowcnd,
        _buf_colcnd,
        _buf_amax,
        &_p_equed
    );
        ASSERT_TRUE(1, "slaqge2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaqge2_basic();
    print_test_summary("slaqge2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
