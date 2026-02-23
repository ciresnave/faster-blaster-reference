/* Test for dlars_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlars_(char *side, int *pivot, int *direct, int *m, int *n, int *k, double *a, int *lda, int *ipiv, double *work);

static void test_dlars_basic(void) {
    TEST_SUITE("dlars_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_pivot = 0;
    int _p_direct = 0;
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static double _buf_work[4] = {0.0};
        dlars_(
        &_p_side,
        &_p_pivot,
        &_p_direct,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_work
    );
        ASSERT_TRUE(1, "dlars_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlars_basic();
    print_test_summary("dlars_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
