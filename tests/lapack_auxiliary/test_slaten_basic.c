/* Test for slaten_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaten_(int *n, float *d, float *e, int *iseed, float *work);

static void test_slaten_basic(void) {
    TEST_SUITE("slaten_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    int _p_iseed = 0;
    static float _buf_work[4] = {0.0f};
        slaten_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_iseed,
        _buf_work
    );
        ASSERT_TRUE(1, "slaten_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaten_basic();
    print_test_summary("slaten_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
