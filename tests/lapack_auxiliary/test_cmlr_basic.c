/* Test for cmlr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cmlr_(int *n, float _Complex *a, int *lda);

static void test_cmlr_basic(void) {
    TEST_SUITE("cmlr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
        cmlr_(
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "cmlr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cmlr_basic();
    print_test_summary("cmlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
