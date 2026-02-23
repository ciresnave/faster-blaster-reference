/* Test for slarc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarc_(char *type, int *n, float *a, float *b, float *c, float *s);

static void test_slarc_basic(void) {
    TEST_SUITE("slarc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_type = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarc_(
        &_p_type,
        &_p_n,
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarc_basic();
    print_test_summary("slarc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
