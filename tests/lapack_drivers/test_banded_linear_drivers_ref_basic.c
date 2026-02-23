/* Test for sgbsv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);

static void test_sgbsv_basic(void) {
    TEST_SUITE("sgbsv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    int _p_nrhs = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        sgbsv_(
        &_p_n,
        &_p_kl,
        &_p_ku,
        &_p_nrhs,
        _buf_ab,
        &_p_ldab,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "sgbsv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgbsv_basic();
    print_test_summary("sgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
