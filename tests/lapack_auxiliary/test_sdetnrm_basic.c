/* Test for sdetnrm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sdetnrm_(float *det, float *base, int *exp);

static void test_sdetnrm_basic(void) {
    TEST_SUITE("sdetnrm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_det[4] = {0.0f};
    static float _buf_base[4] = {0.0f};
    int _p_exp = 0;
        sdetnrm_(
        _buf_det,
        _buf_base,
        &_p_exp
    );
        ASSERT_TRUE(1, "sdetnrm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sdetnrm_basic();
    print_test_summary("sdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
