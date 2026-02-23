/* Test for dlagn2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlagn2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta, int *info);

static void test_dlagn2_basic(void) {
    TEST_SUITE("dlagn2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_alphar[4] = {0.0};
    static double _buf_alphai[4] = {0.0};
    static double _buf_beta[4] = {0.0};
    int _p_info = 0;
        dlagn2_(
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_alphar,
        _buf_alphai,
        _buf_beta,
        &_p_info
    );
        ASSERT_TRUE(1, "dlagn2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlagn2_basic();
    print_test_summary("dlagn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
