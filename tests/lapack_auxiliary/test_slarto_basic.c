/* Test for slarto_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarto_(int *dir, int *m, int *n, float *a, int *lda, float *c, float *s);

static void test_slarto_basic(void) {
    TEST_SUITE("slarto_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_dir = 0;
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarto_(
        &_p_dir,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarto_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarto_basic();
    print_test_summary("slarto_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
