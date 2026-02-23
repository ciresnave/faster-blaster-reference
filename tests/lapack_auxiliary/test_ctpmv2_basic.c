/* Test for ctpmv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ctpmv2_(char *uplo, char *trans, char *diag, int *n, float *ap, float *x, int *incx);

static void test_ctpmv2_basic(void) {
    TEST_SUITE("ctpmv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static float _buf_ap[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
        ctpmv2_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        _buf_ap,
        _buf_x,
        &_p_incx
    );
        ASSERT_TRUE(1, "ctpmv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ctpmv2_basic();
    print_test_summary("ctpmv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
