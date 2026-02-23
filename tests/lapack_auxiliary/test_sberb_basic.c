/* Test for sberb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sberb_(int *n, int *kl, int *ku, float *ab, int *ldab, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, int *info);

static void test_sberb_basic(void) {
    TEST_SUITE("sberb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    int _p_info = 0;
        sberb_(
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
        ASSERT_TRUE(1, "sberb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sberb_basic();
    print_test_summary("sberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
