/* Test for slag2d_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slag2d_(int *m, int *n, float *sa, int *ldsa, double *a, int *lda, int *info);

static void test_slag2d_basic(void) {
    TEST_SUITE("slag2d_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_sa[4] = {0.0f};
    int _p_ldsa = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_info = 0;
        slag2d_(
        &_p_m,
        &_p_n,
        _buf_sa,
        &_p_ldsa,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "slag2d_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slag2d_basic();
    print_test_summary("slag2d_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
