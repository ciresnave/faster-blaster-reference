/* Test for slannb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slannb_(char *norm, int *n, int *k, float *ab, int *ldab, float *work);

static void test_slannb_basic(void) {
    TEST_SUITE("slannb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_work[4] = {0.0f};
        slannb_(
        &_p_norm,
        &_p_n,
        &_p_k,
        _buf_ab,
        &_p_ldab,
        _buf_work
    );
        ASSERT_TRUE(1, "slannb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slannb_basic();
    print_test_summary("slannb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
