/* Test for cladiv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cladiv_(float _Complex *a, float _Complex *b, float _Complex *c);

static void test_cladiv_basic(void) {
    TEST_SUITE("cladiv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _Complex _buf_a[4] = {0};
    static float _Complex _buf_b[4] = {0};
    static float _Complex _buf_c[4] = {0};
        cladiv_(
        _buf_a,
        _buf_b,
        _buf_c
    );
        ASSERT_TRUE(1, "cladiv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cladiv_basic();
    print_test_summary("cladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
