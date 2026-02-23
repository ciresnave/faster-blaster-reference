/* Test for dmlm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dmlm_(int *m, int *n, int *k, double *a, int *lda, double *b, int *ldb, double *c, int *ldc);

static void test_dmlm_basic(void) {
    TEST_SUITE("dmlm_ basic");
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
        dmlm_(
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
        ASSERT_TRUE(1, "dmlm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dmlm_basic();
    print_test_summary("dmlm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
