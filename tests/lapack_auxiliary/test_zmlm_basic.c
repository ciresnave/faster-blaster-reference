/* Test for zmlm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zmlm_(const int *m, const int *n, const int *k, const double *a, const int *lda, const double *b, const int *ldb, double *c, const int *ldc);

static void test_zmlm_basic(void) {
    TEST_SUITE("zmlm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
        zmlm_(
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "zmlm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zmlm_basic();
    print_test_summary("zmlm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
