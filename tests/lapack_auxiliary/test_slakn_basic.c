/* Test for slakn_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slakn_(int *n, float *d, float *e, float *e2, float *kn);

static void test_slakn_basic(void) {
    TEST_SUITE("slakn_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_e2[4] = {0.0f};
    static float _buf_kn[4] = {0.0f};
        slakn_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_e2,
        _buf_kn
    );
        ASSERT_TRUE(1, "slakn_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slakn_basic();
    print_test_summary("slakn_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
