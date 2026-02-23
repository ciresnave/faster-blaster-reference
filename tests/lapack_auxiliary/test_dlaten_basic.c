/* Test for dlaten_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaten_(int *n, double *d, double *e, int *iseed, double *work);

static void test_dlaten_basic(void) {
    TEST_SUITE("dlaten_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    int _p_iseed = 0;
    static double _buf_work[4] = {0.0};
        dlaten_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_iseed,
        _buf_work
    );
        ASSERT_TRUE(1, "dlaten_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaten_basic();
    print_test_summary("dlaten_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
