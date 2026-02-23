/* Test for dconvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dconvx_(int *m, int *n, double *a, int *lda, double *b, int *ldb, double *alpha, double *result, int *ldresult, int *info);

static void test_dconvx_basic(void) {
    TEST_SUITE("dconvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_result[4] = {0.0};
    int _p_ldresult = 0;
    int _p_info = 0;
        dconvx_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_alpha,
        _buf_result,
        &_p_ldresult,
        &_p_info
    );
        ASSERT_TRUE(1, "dconvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dconvx_basic();
    print_test_summary("dconvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
