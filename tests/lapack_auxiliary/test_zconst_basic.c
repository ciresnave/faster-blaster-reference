/* Test for zconst_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zconst_(int *m, int *n, double *alpha_re, double *alpha_im, double *a, int *lda);

static void test_zconst_basic(void) {
    TEST_SUITE("zconst_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_alpha_re[4] = {0.0};
    static double _buf_alpha_im[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        zconst_(
        &_p_m,
        &_p_n,
        _buf_alpha_re,
        _buf_alpha_im,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "zconst_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zconst_basic();
    print_test_summary("zconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
