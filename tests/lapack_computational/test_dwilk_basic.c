/* Test for dwilk_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dwilk_(char *side, char *uvs, int *m, int *n, double *c, double *v, double *pivot, int *info);

static void test_dwilk_basic(void) {
    TEST_SUITE("dwilk_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_uvs = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_v[4] = {0.0};
    static double _buf_pivot[4] = {0.0};
    int _p_info = 0;
        dwilk_(
        &_p_side,
        &_p_uvs,
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_v,
        _buf_pivot,
        &_p_info
    );
        ASSERT_TRUE(1, "dwilk_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dwilk_basic();
    print_test_summary("dwilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
