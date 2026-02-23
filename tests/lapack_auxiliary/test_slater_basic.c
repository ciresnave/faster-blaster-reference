/* Test for slater_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slater_(int *n, float *a, int *lda);

static void test_slater_basic(void) {
    TEST_SUITE("slater_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slater_(
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slater_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slater_basic();
    print_test_summary("slater_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
