/* Test for spivot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spivot_(int *n, float *a, int *lda, int *ipiv);

static void test_spivot_basic(void) {
    TEST_SUITE("spivot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
        spivot_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv
    );
        ASSERT_TRUE(1, "spivot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spivot_basic();
    print_test_summary("spivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
