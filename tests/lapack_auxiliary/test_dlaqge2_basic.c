/* Test for dlaqge2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaqge2_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_dlaqge2_basic(void) {
    TEST_SUITE("dlaqge2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_r[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_rowcnd[4] = {0.0};
    static double _buf_colcnd[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    char _p_equed = 'N';
        dlaqge2_(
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
        ASSERT_TRUE(1, "dlaqge2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaqge2_basic();
    print_test_summary("dlaqge2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
