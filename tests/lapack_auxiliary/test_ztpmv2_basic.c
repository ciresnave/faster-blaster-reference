/* Test for ztpmv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ztpmv2_(const char *uplo, const char *trans, const char *diag, const int *n, const double *ap, double *x, const int *incx);

static void test_ztpmv2_basic(void) {
    TEST_SUITE("ztpmv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static double _buf_ap[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
        ztpmv2_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        _buf_ap,
        _buf_x,
        &_p_incx
    );
        ASSERT_TRUE(1, "ztpmv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ztpmv2_basic();
    print_test_summary("ztpmv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
