/* Test for dtol_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtol_(double *a, double *eps, double *tol);

static void test_dtol_basic(void) {
    TEST_SUITE("dtol_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_eps[4] = {0.0};
    static double _buf_tol[4] = {0.0};
        dtol_(
        _buf_a,
        _buf_eps,
        _buf_tol
    );
        ASSERT_TRUE(1, "dtol_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtol_basic();
    print_test_summary("dtol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
