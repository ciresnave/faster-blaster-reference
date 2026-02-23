/* Test for dcycl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dcycl_(int *m, int *n, double *a, int *lda, int *shift, int *info);

static void test_dcycl_basic(void) {
    TEST_SUITE("dcycl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_shift = 0;
    int _p_info = 0;
        dcycl_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_shift,
        &_p_info
    );
        ASSERT_TRUE(1, "dcycl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dcycl_basic();
    print_test_summary("dcycl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
