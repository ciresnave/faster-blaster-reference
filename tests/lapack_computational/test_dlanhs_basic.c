/* Test for dlanhs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanhs_(const char *norm, int *n, double *a, int *lda, double *work, double *result);

static void test_dlanhs_basic(void) {
    TEST_SUITE("dlanhs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
    static double _buf_result[4] = {0.0};
        dlanhs_(
        &_p_norm,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "dlanhs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlanhs_basic();
    print_test_summary("dlanhs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
