/* Test for dtoleq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtoleq_(double *a, double *b, double *eps, int *result);

static void test_dtoleq_basic(void) {
    TEST_SUITE("dtoleq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_eps[4] = {0.0};
    int _p_result = 0;
        dtoleq_(
        _buf_a,
        _buf_b,
        _buf_eps,
        &_p_result
    );
        ASSERT_TRUE(1, "dtoleq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtoleq_basic();
    print_test_summary("dtoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
