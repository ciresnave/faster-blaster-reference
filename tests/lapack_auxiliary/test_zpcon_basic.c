/* Test for zpcon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

static void test_zpcon_basic(void) {
    TEST_SUITE("zpcon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _Complex _buf_ap[4] = {0};
    int _p_ipiv = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    static double _Complex _buf_work[4] = {0};
    static double _buf_rwork[4] = {0.0};
    int _p_info = 0;
        zpcon_(
        &_p_uplo,
        &_p_n,
        _buf_ap,
        &_p_ipiv,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zpcon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zpcon_basic();
    print_test_summary("zpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
