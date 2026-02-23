/* Test for dgrowf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgrowf_(int *n, double *x, int *incx, double *y, int *incy, double *growth);

static void test_dgrowf_basic(void) {
    TEST_SUITE("dgrowf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
    static double _buf_growth[4] = {0.0};
        dgrowf_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        _buf_growth
    );
        ASSERT_TRUE(1, "dgrowf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgrowf_basic();
    print_test_summary("dgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
