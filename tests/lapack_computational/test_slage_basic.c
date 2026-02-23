/* Test for slage_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slage_(int *m, int *n, float *l, int *ldl, float *u, int *ldu, float *a, int *lda, int *info);

static void test_slage_basic(void) {
    TEST_SUITE("slage_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_l[4] = {0.0f};
    int _p_ldl = 0;
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        slage_(
        &_p_m,
        &_p_n,
        _buf_l,
        &_p_ldl,
        _buf_u,
        &_p_ldu,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "slage_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slage_basic();
    print_test_summary("slage_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
