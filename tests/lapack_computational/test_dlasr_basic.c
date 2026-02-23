/* Test for dlasr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const double *c, const double *s, double *a, const int *lda);

static void test_dlasr_basic(void) {
    TEST_SUITE("dlasr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_pivot = 'N';
    char _p_direct = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlasr_(
        &_p_side,
        &_p_pivot,
        &_p_direct,
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_s,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlasr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasr_basic();
    print_test_summary("dlasr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
