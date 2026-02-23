/* Test for dpcon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpcon_(char *uplo, int *n, double *ap, int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dpcon_basic(void) {
    TEST_SUITE("dpcon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_ap[4] = {0.0};
    int _p_ipiv = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dpcon_(
        &_p_uplo,
        &_p_n,
        _buf_ap,
        &_p_ipiv,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dpcon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpcon_basic();
    print_test_summary("dpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
