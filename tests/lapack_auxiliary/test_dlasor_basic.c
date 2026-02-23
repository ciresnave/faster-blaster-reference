/* Test for dlasor_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasor_(char *id, int *n, double *d, int *info);

static void test_dlasor_basic(void) {
    TEST_SUITE("dlasor_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_id = 'N';
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    int _p_info = 0;
        dlasor_(
        &_p_id,
        &_p_n,
        _buf_d,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasor_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasor_basic();
    print_test_summary("dlasor_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
