/* Test for clahb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clahb_(int *n, int *kd, float *ab, int *ldab);

static void test_clahb_basic(void) {
    TEST_SUITE("clahb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kd = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
        clahb_(
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab
    );
        ASSERT_TRUE(1, "clahb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clahb_basic();
    print_test_summary("clahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
