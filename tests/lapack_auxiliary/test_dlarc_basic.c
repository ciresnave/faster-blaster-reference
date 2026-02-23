/* Test for dlarc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarc_(char *type, int *n, double *a, double *b, double *c, double *s);

static void test_dlarc_basic(void) {
    TEST_SUITE("dlarc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_type = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarc_(
        &_p_type,
        &_p_n,
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarc_basic();
    print_test_summary("dlarc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
