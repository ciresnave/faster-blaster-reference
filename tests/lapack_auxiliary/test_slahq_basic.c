/* Test for slahq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahq_(int *n, float *tau, float *cs, float *work, int *info);

static void test_slahq_basic(void) {
    TEST_SUITE("slahq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_cs[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slahq_(
        &_p_n,
        _buf_tau,
        _buf_cs,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slahq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahq_basic();
    print_test_summary("slahq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
