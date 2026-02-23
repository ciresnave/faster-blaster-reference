/* Test for dlahq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahq_(int *n, double *tau, double *cs, double *work, int *info);

static void test_dlahq_basic(void) {
    TEST_SUITE("dlahq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_cs[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlahq_(
        &_p_n,
        _buf_tau,
        _buf_cs,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahq_basic();
    print_test_summary("dlahq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
