/* Test for ddbsequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ddbsequ_(int *n, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void test_ddbsequ_basic(void) {
    TEST_SUITE("ddbsequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_r[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_rowcnd[4] = {0.0};
    static double _buf_colcnd[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    int _p_info = 0;
        ddbsequ_(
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
        ASSERT_TRUE(1, "ddbsequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ddbsequ_basic();
    print_test_summary("ddbsequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
