/* Test for dlater_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlater_(int *n, double *a, int *lda);

static void test_dlater_basic(void) {
    TEST_SUITE("dlater_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlater_(
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlater_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlater_basic();
    print_test_summary("dlater_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
