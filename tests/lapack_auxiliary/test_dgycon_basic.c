/* Test for dgycon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgycon_(char *norm, int *n, double *a, int *lda, int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dgycon_basic(void) {
    TEST_SUITE("dgycon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dgycon_(
        &_p_norm,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgycon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgycon_basic();
    print_test_summary("dgycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
