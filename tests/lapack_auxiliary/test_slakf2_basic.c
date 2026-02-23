/* Test for slakf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slakf2_(int *m, int *n, float *a, int *lda, float *b, int *ldb, float *z, int *ldz);

static void test_slakf2_basic(void) {
    TEST_SUITE("slakf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
        slakf2_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_z,
        &_p_ldz
    );
        ASSERT_TRUE(1, "slakf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slakf2_basic();
    print_test_summary("slakf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
