/* Test for slaqhb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaqhb_(const char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax, char *equed);

static void test_slaqhb_basic(void) {
    TEST_SUITE("slaqhb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_kd = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_scond[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    char _p_equed = 'N';
        slaqhb_(
        &_p_uplo,
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_equed
    );
        ASSERT_TRUE(1, "slaqhb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaqhb_basic();
    print_test_summary("slaqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
