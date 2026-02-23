/* Test for dlangs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlangs_(const char *norm, int *m, int *n, double *a, int *lda, double *work, double *result);

static void test_dlangs_basic(void) {
    TEST_SUITE("dlangs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
    static double _buf_result[4] = {0.0};
        dlangs_(
        &_p_norm,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "dlangs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlangs_basic();
    print_test_summary("dlangs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
