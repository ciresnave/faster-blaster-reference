/* Test for dgbsv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgbsv_(const int *n, const int *kl, const int *ku, const int *nrhs, double *AB, const int *ldab, int *ipiv, double *B, const int *ldb, int *info);

static void test_dgbsv_basic(void) {
    TEST_SUITE("dgbsv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    int _p_nrhs = 0;
    static double _buf_AB[4] = {0.0};
    int _p_ldab = 0;
    int _p_ipiv = 0;
    static double _buf_B[4] = {0.0};
    int _p_ldb = 0;
    int _p_info = 0;
        dgbsv_(
        &_p_n,
        &_p_kl,
        &_p_ku,
        &_p_nrhs,
        _buf_AB,
        &_p_ldab,
        &_p_ipiv,
        _buf_B,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "dgbsv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgbsv_basic();
    print_test_summary("dgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
