/* Test for zgrow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgrow_(int *n, double *a, int *lda, double *anorm, double *unorm, double *growth, int *info);

static void test_zgrow_basic(void) {
    TEST_SUITE("zgrow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_unorm[4] = {0.0};
    static double _buf_growth[4] = {0.0};
    int _p_info = 0;
        zgrow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_unorm,
        _buf_growth,
        &_p_info
    );
        ASSERT_TRUE(1, "zgrow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgrow_basic();
    print_test_summary("zgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
