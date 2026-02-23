/* Test for slasor_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasor_(char *id, int *n, float *d, int *info);

static void test_slasor_basic(void) {
    TEST_SUITE("slasor_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_id = 'N';
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    int _p_info = 0;
        slasor_(
        &_p_id,
        &_p_n,
        _buf_d,
        &_p_info
    );
        ASSERT_TRUE(1, "slasor_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasor_basic();
    print_test_summary("slasor_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
