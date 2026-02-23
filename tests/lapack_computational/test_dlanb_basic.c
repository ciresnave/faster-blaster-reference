/* Test for dlanb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanb_(const char *norm, int *n, int *k, double *ab, int *ldab, double *work, double *result);

static void test_dlanb_basic(void) {
    TEST_SUITE("dlanb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_work[4] = {0.0};
    static double _buf_result[4] = {0.0};
        dlanb_(
        &_p_norm,
        &_p_n,
        &_p_k,
        _buf_ab,
        &_p_ldab,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "dlanb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlanb_basic();
    print_test_summary("dlanb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
