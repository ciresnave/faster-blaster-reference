/* Test for dlakf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlakf2_(int *m, int *n, double *a, int *lda, double *b, int *ldb, double *z, int *ldz);

static void test_dlakf2_basic(void) {
    TEST_SUITE("dlakf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_z[4] = {0.0};
    int _p_ldz = 0;
        dlakf2_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_z,
        &_p_ldz
    );
        ASSERT_TRUE(1, "dlakf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlakf2_basic();
    print_test_summary("dlakf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
