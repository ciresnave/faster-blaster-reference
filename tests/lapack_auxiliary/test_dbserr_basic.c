/* Test for dbserr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dbserr_(int *n, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *ipiv, double *x, int *ldx, double *xact, int *ldxact, double *ferr, double *berr, int *info);

static void test_dbserr_basic(void) {
    TEST_SUITE("dbserr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_afb[4] = {0.0};
    int _p_ldafb = 0;
    static double _buf_ipiv[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_xact[4] = {0.0};
    int _p_ldxact = 0;
    static double _buf_ferr[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    int _p_info = 0;
        dbserr_(
        &_p_n,
        &_p_nrhs,
        _buf_ab,
        &_p_ldab,
        _buf_afb,
        &_p_ldafb,
        _buf_ipiv,
        _buf_x,
        &_p_ldx,
        _buf_xact,
        &_p_ldxact,
        _buf_ferr,
        _buf_berr,
        &_p_info
    );
        ASSERT_TRUE(1, "dbserr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dbserr_basic();
    print_test_summary("dbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
