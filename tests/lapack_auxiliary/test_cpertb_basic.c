/* Test for cpertb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cpertb_(int *n, float _Complex *a, int *lda, float *pertval);

static void test_cpertb_basic(void) {
    TEST_SUITE("cpertb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _buf_pertval[4] = {0.0f};
        cpertb_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_pertval
    );
        ASSERT_TRUE(1, "cpertb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cpertb_basic();
    print_test_summary("cpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
