/* Test for dlart_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlart_(int *m, int *n, double *c, double *s, double *a, int *lda);

static void test_dlart_basic(void) {
    TEST_SUITE("dlart_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlart_(
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_s,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlart_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlart_basic();
    print_test_summary("dlart_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
