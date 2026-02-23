/* Test for sprec_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sprec_(float *anorm, float *bnorm, float *xnorm, float *prec);

static void test_sprec_basic(void) {
    TEST_SUITE("sprec_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_anorm[4] = {0.0f};
    static float _buf_bnorm[4] = {0.0f};
    static float _buf_xnorm[4] = {0.0f};
    static float _buf_prec[4] = {0.0f};
        sprec_(
        _buf_anorm,
        _buf_bnorm,
        _buf_xnorm,
        _buf_prec
    );
        ASSERT_TRUE(1, "sprec_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sprec_basic();
    print_test_summary("sprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
