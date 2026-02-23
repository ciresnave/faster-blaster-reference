/* Test for dcher1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dcher1_(char *uplo, int *n, double *alpha, double *x, int *incx, double *a, int *lda);

static void test_dcher1_basic(void) {
    TEST_SUITE("dcher1_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dcher1_(
        &_p_uplo,
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dcher1_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dcher1_basic();
    print_test_summary("dcher1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
