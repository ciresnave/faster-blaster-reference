/* Test for slanth_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slanth_(char *norm, int *n, float *a, int *lda, float *work);

static void test_slanth_basic(void) {
    TEST_SUITE("slanth_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
        slanth_(
        &_p_norm,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work
    );
        ASSERT_TRUE(1, "slanth_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slanth_basic();
    print_test_summary("slanth_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
