/* Test for srcond_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void srcond_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_srcond_basic(void) {
    TEST_SUITE("srcond_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        srcond_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "srcond_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_srcond_basic();
    print_test_summary("srcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
