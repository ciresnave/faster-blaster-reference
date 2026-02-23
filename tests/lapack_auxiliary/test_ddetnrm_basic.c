/* Test for ddetnrm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ddetnrm_(double *det, double *base, int *exp);

static void test_ddetnrm_basic(void) {
    TEST_SUITE("ddetnrm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_det[4] = {0.0};
    static double _buf_base[4] = {0.0};
    int _p_exp = 0;
        ddetnrm_(
        _buf_det,
        _buf_base,
        &_p_exp
    );
        ASSERT_TRUE(1, "ddetnrm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ddetnrm_basic();
    print_test_summary("ddetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
