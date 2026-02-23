/* Test for dlaqhb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaqhb_(const char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax, char *equed);

static void test_dlaqhb_basic(void) {
    TEST_SUITE("dlaqhb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_kd = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_s[4] = {0.0};
    static double _buf_scond[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    char _p_equed = 'N';
        dlaqhb_(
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
        ASSERT_TRUE(1, "dlaqhb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaqhb_basic();
    print_test_summary("dlaqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
