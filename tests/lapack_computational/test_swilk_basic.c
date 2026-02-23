/* Test for swilk_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void swilk_(char *side, char *uvs, int *m, int *n, float *c, float *v, float *pivot, int *info);

static void test_swilk_basic(void) {
    TEST_SUITE("swilk_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_uvs = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_v[4] = {0.0f};
    static float _buf_pivot[4] = {0.0f};
    int _p_info = 0;
        swilk_(
        &_p_side,
        &_p_uvs,
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_v,
        _buf_pivot,
        &_p_info
    );
        ASSERT_TRUE(1, "swilk_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_swilk_basic();
    print_test_summary("swilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
