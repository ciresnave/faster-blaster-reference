/* Test for slacsf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slacsf_(int *n, float *d, float *s, int *info);

static void test_slacsf_basic(void) {
    TEST_SUITE("slacsf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    int _p_info = 0;
        slacsf_(
        &_p_n,
        _buf_d,
        _buf_s,
        &_p_info
    );
        ASSERT_TRUE(1, "slacsf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slacsf_basic();
    print_test_summary("slacsf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
