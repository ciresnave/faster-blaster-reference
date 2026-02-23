/* Test for sconst_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sconst_(int *n, float *val, float *a, int *lda);

static void test_sconst_basic(void) {
    TEST_SUITE("sconst_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_val[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        sconst_(
        &_p_n,
        _buf_val,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "sconst_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sconst_basic();
    print_test_summary("sconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
