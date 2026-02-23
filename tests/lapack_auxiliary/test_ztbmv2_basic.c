/* Test for ztbmv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ztbmv2_(char *uplo, char *trans, char *diag, int *n, int *k, double *a, int *lda, double *x, int *incx, double *y, int *incy);

static void test_ztbmv2_basic(void) {
    TEST_SUITE("ztbmv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
        ztbmv2_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy
    );
        ASSERT_TRUE(1, "ztbmv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ztbmv2_basic();
    print_test_summary("ztbmv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
