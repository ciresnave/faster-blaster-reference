/* Test for dtiequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtiequ_(int *n, double *d, double *e, double *s, double *scond, double *amax, int *info);

static void test_dtiequ_basic(void) {
    TEST_SUITE("dtiequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_scond[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    int _p_info = 0;
        dtiequ_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_info
    );
        ASSERT_TRUE(1, "dtiequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtiequ_basic();
    print_test_summary("dtiequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
