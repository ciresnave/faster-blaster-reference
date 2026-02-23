/* Test for dlansy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlansy2_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);

static void test_dlansy2_basic(void) {
    TEST_SUITE("dlansy2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
        dlansy2_(
        &_p_norm,
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work
    );
        ASSERT_TRUE(1, "dlansy2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlansy2_basic();
    print_test_summary("dlansy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
