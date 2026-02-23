/* Test for sdbsequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sdbsequ_(int *n, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void test_sdbsequ_basic(void) {
    TEST_SUITE("sdbsequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_r[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_rowcnd[4] = {0.0f};
    static float _buf_colcnd[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    int _p_info = 0;
        sdbsequ_(
        &_p_n,
        _buf_ab,
        &_p_ldab,
        _buf_r,
        _buf_c,
        _buf_rowcnd,
        _buf_colcnd,
        _buf_amax,
        &_p_info
    );
        ASSERT_TRUE(1, "sdbsequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sdbsequ_basic();
    print_test_summary("sdbsequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
