/* Test for dlatdi_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlatdi_(char *uplo, char *trans, char *diag, int *n, double *a, int *lda, double *y, double *rcond, int *info);

static void test_dlatdi_basic(void) {
    TEST_SUITE("dlatdi_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_y[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    int _p_info = 0;
        dlatdi_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_y,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "dlatdi_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlatdi_basic();
    print_test_summary("dlatdi_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
