/* Test for zhemv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zhemv2_(char *uplo, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta, double *y, int *incy);

static void test_zhemv2_basic(void) {
    TEST_SUITE("zhemv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_beta[4] = {0.0};
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
        zhemv2_(
        &_p_uplo,
        &_p_n,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_beta,
        _buf_y,
        &_p_incy
    );
        ASSERT_TRUE(1, "zhemv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhemv2_basic();
    print_test_summary("zhemv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
