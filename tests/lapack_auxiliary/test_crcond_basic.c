/* Test for crcond_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void crcond_(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_crcond_basic(void) {
    TEST_SUITE("crcond_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        crcond_(
        &_p_norm,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "crcond_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_crcond_basic();
    print_test_summary("crcond_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
