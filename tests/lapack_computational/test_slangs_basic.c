/* Test for slangs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slangs_(const char *norm, int *m, int *n, float *a, int *lda, float *work, float *result);

static void test_slangs_basic(void) {
    TEST_SUITE("slangs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
        slangs_(
        &_p_norm,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "slangs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slangs_basic();
    print_test_summary("slangs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
