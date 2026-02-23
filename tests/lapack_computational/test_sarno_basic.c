/* Test for sarno_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sarno_(int *n, float *a, int *lda, float *arn, float *arnorm, int *info);

static void test_sarno_basic(void) {
    TEST_SUITE("sarno_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_arn[4] = {0.0f};
    static float _buf_arnorm[4] = {0.0f};
    int _p_info = 0;
        sarno_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_arn,
        _buf_arnorm,
        &_p_info
    );
        ASSERT_TRUE(1, "sarno_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sarno_basic();
    print_test_summary("sarno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
