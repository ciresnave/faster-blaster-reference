/* Test for cnstb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cnstb_(int *n, float _Complex *a, int *lda, int *info);

static void test_cnstb_basic(void) {
    TEST_SUITE("cnstb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    int _p_info = 0;
        cnstb_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "cnstb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cnstb_basic();
    print_test_summary("cnstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
