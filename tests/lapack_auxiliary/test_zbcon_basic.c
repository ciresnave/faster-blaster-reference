/* Test for zbcon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zbcon_(char *norm, int *n, float *ab, int *ldab, float *anorm, float *rcond, float *work, float *rwork, int *info);

static void test_zbcon_basic(void) {
    TEST_SUITE("zbcon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    static float _buf_rwork[4] = {0.0f};
    int _p_info = 0;
        zbcon_(
        &_p_norm,
        &_p_n,
        _buf_ab,
        &_p_ldab,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zbcon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zbcon_basic();
    print_test_summary("zbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
