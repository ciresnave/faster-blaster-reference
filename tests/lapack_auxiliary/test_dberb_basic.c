/* Test for dberb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dberb_(int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, int *info);

static void test_dberb_basic(void) {
    TEST_SUITE("dberb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    int _p_ipiv = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_ferr[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    int _p_info = 0;
        dberb_(
        &_p_n,
        &_p_kl,
        &_p_ku,
        _buf_ab,
        &_p_ldab,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_ferr,
        _buf_berr,
        &_p_info
    );
        ASSERT_TRUE(1, "dberb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dberb_basic();
    print_test_summary("dberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
