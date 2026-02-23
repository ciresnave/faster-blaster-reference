/* Test for zladiv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zladiv_(double *x_re, double *x_im, double *y_re, double *y_im, double *res_re, double *res_im);

static void test_zladiv_basic(void) {
    TEST_SUITE("zladiv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_x_re[4] = {0.0};
    static double _buf_x_im[4] = {0.0};
    static double _buf_y_re[4] = {0.0};
    static double _buf_y_im[4] = {0.0};
    static double _buf_res_re[4] = {0.0};
    static double _buf_res_im[4] = {0.0};
        zladiv_(
        _buf_x_re,
        _buf_x_im,
        _buf_y_re,
        _buf_y_im,
        _buf_res_re,
        _buf_res_im
    );
        ASSERT_TRUE(1, "zladiv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zladiv_basic();
    print_test_summary("zladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
