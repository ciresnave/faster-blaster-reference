/* Test for dlarto_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarto_(int *dir, int *m, int *n, double *a, int *lda, double *c, double *s);

static void test_dlarto_basic(void) {
    TEST_SUITE("dlarto_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_dir = 0;
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarto_(
        &_p_dir,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarto_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarto_basic();
    print_test_summary("dlarto_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
