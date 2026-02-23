/* Test for sbcon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sbcon_(char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *anorm, float *rcond, float *work, int *info);

static void test_sbcon_basic(void) {
    TEST_SUITE("sbcon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    int _p_kd = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sbcon_(
        &_p_uplo,
        &_p_diag,
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sbcon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sbcon_basic();
    print_test_summary("sbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
