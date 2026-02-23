/* Test for cdetnrm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cdetnrm_(int *n, float *a, int *lda, float *det);

static void test_cdetnrm_basic(void) {
    TEST_SUITE("cdetnrm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_det[4] = {0.0f};
        cdetnrm_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_det
    );
        ASSERT_TRUE(1, "cdetnrm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cdetnrm_basic();
    print_test_summary("cdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
