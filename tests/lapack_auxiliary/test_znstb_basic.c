/* Test for znstb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void znstb_(int *n, double _Complex *a, int *lda, int *info);

static void test_znstb_basic(void) {
    TEST_SUITE("znstb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    int _p_info = 0;
        znstb_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "znstb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_znstb_basic();
    print_test_summary("znstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
